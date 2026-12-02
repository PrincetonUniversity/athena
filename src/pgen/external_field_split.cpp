//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file external_field_split.cpp
//! \brief Fixed external magnetic field applied by an operator-split step.
//!
//! A uniform gas fills a 2D or 3D Cartesian box. A fixed straight line current along x3
//! through (x1, x2) = (0, 0) produces the external field
//!   - B0 = (f0/R) e_phi            for R >= rcore,
//!   - B0 = (f0*R/rcore^2) e_phi    for R <  rcore (uniform current in the core),
//!
//! where R is the distance from the line. B0 is held out of the evolved field b and never
//! changes. After each step of the time integrator, MeshBlock::UserWorkInLoop() applies
//! the coupling of the gas to B0 as an operator-split step with two parts:
//!   - induction: db/dt = curl(v x B0), written as the edge EMF E = -v x B0 and applied
//!     with the constrained-transport curl, so div(b) stays at round-off;
//!   - force: d(rho v)/dt = J x B0, with J = curl(b) on the cell edges. The force is the
//!     exact discrete adjoint of the induction term (on a uniform grid), so to first
//!     order in dt the two parts move energy between b and the gas without creating or
//!     destroying it.
//!
//! The gas pressure is not changed by the split step: the total energy changes by the
//! change of the kinetic and magnetic energy. In continuous time this change sums to zero
//! (apart from Poynting flux through the domain boundary). The time-discrete split step
//! leaves a net change, which this problem generator records in user history outputs:
//!   - dE_split:      sum over all split steps of the change of the total energy (the
//!                    magnetic energy taken from the cell-centered field, as in the
//!                    energy equation of the code);
//!   - dE_split_face: the same, with the magnetic energy taken from the face-centered
//!                    field, the norm in which the force is the adjoint of the induction
//!                    term. It isolates the time-splitting error from the difference
//!                    between the face and cell-centered magnetic energies;
//!   - divb_max:      maximum over cells of |div b| times the cell width;
//!   - b_max:         maximum over cells of |b| (cell-centered).
//!
//! Input parameters (block <problem>):
//!   - split = induction_force: first order, induction over dt, then force over dt;
//!   - split = force_induction: first order, force over dt, then induction over dt;
//!   - split = strang:          second order, force over dt/2, induction over dt, force
//!                              over dt/2 (the default);
//!   - f0, rcore:              strength (R*B_phi) and core radius of the external field;
//!   - d0, p0:                 density and pressure of the uniform gas;
//!   - seed_v1, seed_v2, seed_v3, seed_x1, seed_x2, seed_width: velocity amplitude,
//!     center, and width of a Gaussian velocity perturbation that starts the evolution.
//!
//! The main time step only sees b, so a user time step limit adds the fast speed of the
//! full field b + B0. The split step changes the active cells and faces of each
//! MeshBlock; Mesh::UserWorkInLoop() then exchanges the ghost zones and reapplies the
//! physical boundary conditions, so that the next step starts from a consistent state.
//!
//! Newtonian MHD only: the setup, the split step and the time step limit use the
//! Newtonian momentum, energy and fast speed, so a build with special or general
//! relativity (configure -s or -g) stops at compile time.
//!
//! Limits, checked at startup:
//!   - the x1 and x2 boundaries must not be periodic, since B0 is not;
//!   - the grid must be uniform (x1rat = x2rat = x3rat = 1): only then is the force the
//!     adjoint of the induction term;
//!   - no mesh refinement: the split step has no coarse/fine EMF correction;
//!   - no runtime load balancing (loadbalancing/balancer = default): the energy sums in
//!     ruser_meshblock_data are not carried when a MeshBlock moves;
//!   - time/xorder up to 3: the ghost-zone refresh uses the second-order conversion to
//!     primitive variables.
//========================================================================================

// C headers

// C++ headers
#include <algorithm>  // max(), min()
#include <cmath>      // abs(), exp(), sqrt()
#include <cstring>    // strcmp()
#include <limits>     // numeric_limits
#include <sstream>    // stringstream
#include <stdexcept>  // runtime_error
#include <string>     // string
#include <vector>     // vector

// Athena++ headers
#include "../athena.hpp"
#include "../athena_arrays.hpp"
#include "../bvals/bvals.hpp"
#include "../coordinates/coordinates.hpp"
#include "../eos/eos.hpp"
#include "../field/field.hpp"
#include "../hydro/hydro.hpp"
#include "../mesh/mesh.hpp"
#include "../parameter_input.hpp"

#if !MAGNETIC_FIELDS_ENABLED
#error "This problem generator requires magnetic fields"
#endif
#if RELATIVISTIC_DYNAMICS
#error "This problem generator requires Newtonian dynamics (configure without -s or -g)"
#endif

namespace {
enum class SplitScheme {induction_force, force_induction, strang};
SplitScheme split_scheme;
Real f0, rcore;  // external field: B_phi = f0/R outside the core

void ExternalField(Real x1, Real x2, Real &b0x1, Real &b0x2);
void EdgeEMF(MeshBlock *pmb, const AthenaArray<Real> &vel, EdgeField &emf);
void FaceUpdate(MeshBlock *pmb, const EdgeField &emf, Real dt, FaceField &b);
void EdgeForce(MeshBlock *pmb, const FaceField &b, int ng, EdgeField &fe,
               AthenaArray<Real> &fe3y);
void Kick(MeshBlock *pmb, const EdgeField &fe, const AthenaArray<Real> &fe3y, Real dt,
          int ng, AthenaArray<Real> &vel);
Real FaceMagneticEnergy(MeshBlock *pmb, int k, int j, int i);
Real FullFieldTimeStep(MeshBlock *pmb);
Real SplitEnergy(MeshBlock *pmb, int iout);
Real DivBMax(MeshBlock *pmb, int iout);
Real BMax(MeshBlock *pmb, int iout);
} // namespace

//========================================================================================
//! \fn void Mesh::InitUserMeshData(ParameterInput *pin)
//! \brief Reads the external field and split scheme, checks the setup, and enrolls the
//!        user history outputs and the user time step.
//========================================================================================

void Mesh::InitUserMeshData(ParameterInput *pin) {
  std::stringstream msg;
  if (std::strcmp(COORDINATE_SYSTEM, "cartesian") != 0) {
    msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
        << "This problem generator requires Cartesian coordinates" << std::endl;
    ATHENA_ERROR(msg);
  }
  if (!f2) {
    msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
        << "This problem generator requires a 2D or 3D mesh" << std::endl;
    ATHENA_ERROR(msg);
  }
  if (NGHOST < 2) {
    msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
        << "This problem generator requires at least 2 ghost cells" << std::endl;
    ATHENA_ERROR(msg);
  }
  const char *bc_names[4] = {"ix1_bc", "ox1_bc", "ix2_bc", "ox2_bc"};
  for (int n=0; n<4; ++n) {
    std::string bc = pin->GetString("mesh", bc_names[n]);
    if (bc == "periodic" || bc == "shear_periodic") {
      msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
          << "mesh/" << bc_names[n] << " must not be periodic: the external field "
          << "is not periodic in x1 and x2" << std::endl;
      ATHENA_ERROR(msg);
    }
  }
  const char *rat_names[3] = {"x1rat", "x2rat", "x3rat"};
  for (int n=0; n<3; ++n) {
    if (pin->GetOrAddReal("mesh", rat_names[n], 1.0) != 1.0) {
      msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
          << "mesh/" << rat_names[n] << " must be 1: the force is the adjoint of the "
          << "induction term only on a uniform grid" << std::endl;
      ATHENA_ERROR(msg);
    }
  }
  if (multilevel) {
    msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
        << "Mesh refinement is not supported: the split step has no coarse/fine EMF "
        << "correction" << std::endl;
    ATHENA_ERROR(msg);
  }
  if (pin->GetOrAddString("time", "xorder", "2") == "4") {
    msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
        << "time/xorder = 4 is not supported: the ghost-zone refresh after the split "
        << "step uses the second-order conversion to primitive variables" << std::endl;
    ATHENA_ERROR(msg);
  }
  if (pin->GetOrAddString("loadbalancing", "balancer", "default") != "default") {
    msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
        << "loadbalancing/balancer must be default: the energy sums in "
        << "ruser_meshblock_data are not carried when a MeshBlock moves" << std::endl;
    ATHENA_ERROR(msg);
  }

  f0 = pin->GetReal("problem", "f0");
  rcore = pin->GetReal("problem", "rcore");
  if (!(rcore > 0.0)) {
    msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
        << "problem/rcore must be positive" << std::endl;
    ATHENA_ERROR(msg);
  }
  std::string split = pin->GetOrAddString("problem", "split", "strang");
  if (split == "induction_force") {
    split_scheme = SplitScheme::induction_force;
  } else if (split == "force_induction") {
    split_scheme = SplitScheme::force_induction;
  } else if (split == "strang") {
    split_scheme = SplitScheme::strang;
  } else {
    msg << "### FATAL ERROR in external_field_split.cpp ProblemGenerator" << std::endl
        << "problem/split = " << split << " is not one of induction_force, "
        << "force_induction, strang" << std::endl;
    ATHENA_ERROR(msg);
  }

  AllocateUserHistoryOutput(4);
  EnrollUserHistoryOutput(0, SplitEnergy, "dE_split");
  EnrollUserHistoryOutput(1, SplitEnergy, "dE_split_face");
  EnrollUserHistoryOutput(2, DivBMax, "divb_max", UserHistoryOperation::max);
  EnrollUserHistoryOutput(3, BMax, "b_max", UserHistoryOperation::max);
  EnrollUserTimeStepFunction(FullFieldTimeStep);
  return;
}

//========================================================================================
//! \fn void MeshBlock::InitUserMeshBlockData(ParameterInput *pin)
//! \brief Allocates the running sums of the energy changes made by the split step:
//!        element 0 with the cell-centered and element 1 with the face-centered magnetic
//!        energy. They are stored in ruser_meshblock_data so they survive restarts.
//========================================================================================

void MeshBlock::InitUserMeshBlockData(ParameterInput *pin) {
  AllocateRealUserMeshBlockDataField(1);
  ruser_meshblock_data[0].NewAthenaArray(2);
  return;
}

//========================================================================================
//! \fn void MeshBlock::ProblemGenerator(ParameterInput *pin)
//! \brief Uniform gas with a Gaussian velocity perturbation and no evolved field.
//========================================================================================

void MeshBlock::ProblemGenerator(ParameterInput *pin) {
  Real d0 = pin->GetOrAddReal("problem", "d0", 1.0);
  Real p0 = pin->GetOrAddReal("problem", "p0", 0.6);
  Real v1 = pin->GetOrAddReal("problem", "seed_v1", 0.1);
  Real v2 = pin->GetOrAddReal("problem", "seed_v2", 0.0);
  Real v3 = pin->GetOrAddReal("problem", "seed_v3", 0.0);
  Real xc1 = pin->GetOrAddReal("problem", "seed_x1", 0.3);
  Real xc2 = pin->GetOrAddReal("problem", "seed_x2", 0.0);
  Real width = pin->GetOrAddReal("problem", "seed_width", 0.1);

  for (int k=ks; k<=ke; ++k) {
    for (int j=js; j<=je; ++j) {
      for (int i=is; i<=ie; ++i) {
        Real r2 = SQR(pcoord->x1v(i) - xc1) + SQR(pcoord->x2v(j) - xc2);
        Real shape = std::exp(-r2/SQR(width));
        phydro->u(IDN,k,j,i) = d0;
        phydro->u(IM1,k,j,i) = d0*v1*shape;
        phydro->u(IM2,k,j,i) = d0*v2*shape;
        phydro->u(IM3,k,j,i) = d0*v3*shape;
        if (NON_BAROTROPIC_EOS) {
          phydro->u(IEN,k,j,i) = p0/(peos->GetGamma() - 1.0)
                                 + 0.5*d0*(SQR(v1) + SQR(v2) + SQR(v3))*SQR(shape);
        }
      }
    }
  }

  // no evolved field at t = 0: the external field induces b
  for (int k=ks; k<=ke; ++k) {
    for (int j=js; j<=je; ++j) {
      for (int i=is; i<=ie+1; ++i) {
        pfield->b.x1f(k,j,i) = 0.0;
      }
    }
  }
  for (int k=ks; k<=ke; ++k) {
    for (int j=js; j<=je+1; ++j) {
      for (int i=is; i<=ie; ++i) {
        pfield->b.x2f(k,j,i) = 0.0;
      }
    }
  }
  for (int k=ks; k<=ke+1; ++k) {
    for (int j=js; j<=je; ++j) {
      for (int i=is; i<=ie; ++i) {
        pfield->b.x3f(k,j,i) = 0.0;
      }
    }
  }
  return;
}

//========================================================================================
//! \fn void MeshBlock::UserWorkInLoop()
//! \brief Operator-split step of the external field B0 after each integrator step.
//!
//! The velocity is copied to a work array that includes the ghost cells. A force part
//! before the induction is applied to the ghost layers of the copy as well, so that the
//! induction part computes the same EMF on a shared edge in both MeshBlocks, and the
//! shared faces stay identical. The induction part updates the faces of the active cells
//! and of the first ghost layer, so that a force part after the induction uses the
//! updated current on all edges of the active cells. Only the active cells and faces keep
//! the result. For the Strang step, those first-ghost-layer faces are exact only if the
//! first half force also reaches the second ghost layer, which needs at least 3 ghost
//! cells (configure --nghost=3). With 2 ghost cells, the second half force in the cells
//! next to a MeshBlock boundary differs at third order in dt per step.
//========================================================================================

void MeshBlock::UserWorkInLoop() {
  const Real dt = pmy_mesh->dt;
  FaceField &b = pfield->b;
  AthenaArray<Real> &u = phydro->u, &w = phydro->w, &bcc = pfield->bcc;

  // velocity in all cells; energy of the active cells before the split step
  AthenaArray<Real> vel(3, ncells3, ncells2, ncells1);
  AthenaArray<Real> e_old(ncells3, ncells2, ncells1);
  for (int n=0; n<3; ++n) {
    for (int k=0; k<ncells3; ++k) {
      for (int j=0; j<ncells2; ++j) {
        for (int i=0; i<ncells1; ++i) {
          vel(n,k,j,i) = w(IVX+n,k,j,i);
        }
      }
    }
  }
  Real e_face_old = 0.0;
  for (int k=ks; k<=ke; ++k) {
    for (int j=js; j<=je; ++j) {
      for (int i=is; i<=ie; ++i) {
        Real ke_cell = 0.5*w(IDN,k,j,i)*(SQR(vel(0,k,j,i)) + SQR(vel(1,k,j,i))
                                          + SQR(vel(2,k,j,i)));
        Real me_cell = 0.5*(SQR(bcc(IB1,k,j,i)) + SQR(bcc(IB2,k,j,i))
                            + SQR(bcc(IB3,k,j,i)));
        e_old(k,j,i) = ke_cell + me_cell;
        e_face_old += (ke_cell + FaceMagneticEnergy(this, k, j, i))
                      *pcoord->GetCellVolume(k,j,i);
      }
    }
  }

  EdgeField emf(ncells3, ncells2, ncells1);  // EMF, then the force, on the edges
  AthenaArray<Real> fe3y(ncells3, ncells2+1, ncells1+1);
  const int ng_half = (NGHOST >= 3) ? 2 : 1;  // ghost layers of the first half force
  switch (split_scheme) {
    case SplitScheme::induction_force:
      EdgeEMF(this, vel, emf);
      FaceUpdate(this, emf, dt, b);
      EdgeForce(this, b, 0, emf, fe3y);
      Kick(this, emf, fe3y, dt, 0, vel);
      break;
    case SplitScheme::force_induction:
      EdgeForce(this, b, 1, emf, fe3y);
      Kick(this, emf, fe3y, dt, 1, vel);
      EdgeEMF(this, vel, emf);
      FaceUpdate(this, emf, dt, b);
      break;
    case SplitScheme::strang:
      EdgeForce(this, b, ng_half, emf, fe3y);
      Kick(this, emf, fe3y, 0.5*dt, ng_half, vel);
      EdgeEMF(this, vel, emf);
      FaceUpdate(this, emf, dt, b);
      EdgeForce(this, b, 0, emf, fe3y);
      Kick(this, emf, fe3y, 0.5*dt, 0, vel);
      break;
  }

  // store the result in the active cells; the internal energy is unchanged
  pfield->CalculateCellCenteredField(b, bcc, pcoord, is, ie, js, je, ks, ke);
  Real de_cell = 0.0, e_face_new = 0.0;
  for (int k=ks; k<=ke; ++k) {
    for (int j=js; j<=je; ++j) {
      for (int i=is; i<=ie; ++i) {
        Real d = w(IDN,k,j,i);
        for (int n=0; n<3; ++n) {
          w(IVX+n,k,j,i) = vel(n,k,j,i);
          u(IM1+n,k,j,i) = d*vel(n,k,j,i);
        }
        Real ke_cell = 0.5*d*(SQR(vel(0,k,j,i)) + SQR(vel(1,k,j,i))
                              + SQR(vel(2,k,j,i)));
        Real me_cell = 0.5*(SQR(bcc(IB1,k,j,i)) + SQR(bcc(IB2,k,j,i))
                            + SQR(bcc(IB3,k,j,i)));
        Real de = ke_cell + me_cell - e_old(k,j,i);
        if (NON_BAROTROPIC_EOS) u(IEN,k,j,i) += de;
        Real vol = pcoord->GetCellVolume(k,j,i);
        de_cell += de*vol;
        e_face_new += (ke_cell + FaceMagneticEnergy(this, k, j, i))*vol;
      }
    }
  }
  ruser_meshblock_data[0](0) += de_cell;
  ruser_meshblock_data[0](1) += e_face_new - e_face_old;
  return;
}

//========================================================================================
//! \fn void Mesh::UserWorkInLoop()
//! \brief Refreshes the ghost zones after the split step of all MeshBlocks.
//!
//! The split step changes the active cells and faces after the last boundary exchange
//! of the step. Without a new exchange, the first stage of the next step would combine
//! updated active cells with ghost cells from before the split step, so that the two
//! MeshBlocks sharing a face would compute different fluxes there. This exchanges the
//! conserved variables and the face-centered field, recomputes the primitive variables
//! and the cell-centered field, and reapplies the physical boundary conditions, as the
//! end of each stage of the time integrator does.
//========================================================================================

void Mesh::UserWorkInLoop() {
  // only the hydro and field variables change in the split step, so only they are
  // exchanged (receives posted for other variables would never be matched)
  for (int nb=0; nb<nblocal; ++nb) {
    MeshBlock *pmb = my_blocks(nb);
    std::vector<BoundaryVariable *> bvars{&pmb->phydro->hbvar, &pmb->pfield->fbvar};
    pmb->pbval->StartReceivingSubset(BoundaryCommSubset::mesh_init, bvars);
  }
  for (int nb=0; nb<nblocal; ++nb) {
    MeshBlock *pmb = my_blocks(nb);
    pmb->phydro->hbvar.SwapHydroQuantity(pmb->phydro->u, HydroBoundaryQuantity::cons);
    pmb->phydro->hbvar.SendBoundaryBuffers();
    pmb->pfield->fbvar.SendBoundaryBuffers();
  }
  for (int nb=0; nb<nblocal; ++nb) {
    MeshBlock *pmb = my_blocks(nb);
    std::vector<BoundaryVariable *> bvars{&pmb->phydro->hbvar, &pmb->pfield->fbvar};
    pmb->phydro->hbvar.ReceiveAndSetBoundariesWithWait();
    pmb->pfield->fbvar.ReceiveAndSetBoundariesWithWait();
    pmb->pbval->ClearBoundarySubset(BoundaryCommSubset::mesh_init, bvars);
  }
  for (int nb=0; nb<nblocal; ++nb) {
    MeshBlock *pmb = my_blocks(nb);
    BoundaryValues *pbval = pmb->pbval;
    Hydro *ph = pmb->phydro;
    Field *pf = pmb->pfield;
    // active cells, and the ghost cells that hold neighbor data
    int il = pmb->is, iu = pmb->ie, jl = pmb->js, ju = pmb->je,
        kl = pmb->ks, ku = pmb->ke;
    if (pbval->nblevel[1][1][0] != -1) il -= NGHOST;
    if (pbval->nblevel[1][1][2] != -1) iu += NGHOST;
    if (pbval->nblevel[1][0][1] != -1) jl -= NGHOST;
    if (pbval->nblevel[1][2][1] != -1) ju += NGHOST;
    if (pmb->block_size.nx3 > 1) {
      if (pbval->nblevel[0][1][1] != -1) kl -= NGHOST;
      if (pbval->nblevel[2][1][1] != -1) ku += NGHOST;
    }
    pmb->peos->ConservedToPrimitive(ph->u, ph->w1, pf->b, ph->w, pf->bcc, pmb->pcoord,
                                    il, iu, jl, ju, kl, ku);
    ph->hbvar.SwapHydroQuantity(ph->w, HydroBoundaryQuantity::prim);
    pbval->ApplyPhysicalBoundaries(time + dt, dt, pbval->bvars_main_int);
  }
  return;
}

namespace {
//----------------------------------------------------------------------------------------
//! \fn void ExternalField(Real x1, Real x2, Real &b0x1, Real &b0x2)
//! \brief Field of the line current at (x1, x2); its x3 component is zero.

void ExternalField(Real x1, Real x2, Real &b0x1, Real &b0x2) {
  Real g = f0/std::max(SQR(x1) + SQR(x2), SQR(rcore));
  b0x1 = -g*x2;
  b0x2 = g*x1;
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void EdgeEMF(MeshBlock *pmb, const AthenaArray<Real> &vel, EdgeField &emf)
//! \brief EMF E = -v x B0 on the edges of the active cells and of the first ghost layer.
//!        v on an edge is the mean of the cells that share the edge (4 cells in 3D, and
//!        2 cells for the x1 and x2 edges in 2D).

void EdgeEMF(MeshBlock *pmb, const AthenaArray<Real> &vel, EdgeField &emf) {
  Coordinates *pco = pmb->pcoord;
  const bool f3 = pmb->pmy_mesh->f3;
  const int g3 = f3 ? 1 : 0;
  const int il = pmb->is - 1, iu = pmb->ie + 1, jl = pmb->js - 1, ju = pmb->je + 1;
  const int kl = pmb->ks - g3, ku = pmb->ke + g3;
  Real b0x1, b0x2;
  // x1 edges at (x1v(i), x2f(j), x3f(k)): E1 = v3*B0_2
  for (int k=kl; k<=ku+1; ++k) {
    const int k0 = f3 ? k-1 : pmb->ks, k1 = f3 ? k : pmb->ks;
    for (int j=jl; j<=ju+1; ++j) {
      for (int i=il; i<=iu; ++i) {
        Real v3 = 0.25*(vel(2,k0,j-1,i) + vel(2,k0,j,i) + vel(2,k1,j-1,i)
                        + vel(2,k1,j,i));
        ExternalField(pco->x1v(i), pco->x2f(j), b0x1, b0x2);
        emf.x1e(k,j,i) = v3*b0x2;
      }
    }
  }
  // x2 edges at (x1f(i), x2v(j), x3f(k)): E2 = -v3*B0_1
  for (int k=kl; k<=ku+1; ++k) {
    const int k0 = f3 ? k-1 : pmb->ks, k1 = f3 ? k : pmb->ks;
    for (int j=jl; j<=ju; ++j) {
      for (int i=il; i<=iu+1; ++i) {
        Real v3 = 0.25*(vel(2,k0,j,i-1) + vel(2,k0,j,i) + vel(2,k1,j,i-1)
                        + vel(2,k1,j,i));
        ExternalField(pco->x1f(i), pco->x2v(j), b0x1, b0x2);
        emf.x2e(k,j,i) = -v3*b0x1;
      }
    }
  }
  // x3 edges at (x1f(i), x2f(j), x3v(k)): E3 = -(v1*B0_2 - v2*B0_1)
  for (int k=kl; k<=ku; ++k) {
    for (int j=jl; j<=ju+1; ++j) {
      for (int i=il; i<=iu+1; ++i) {
        Real v1 = 0.25*(vel(0,k,j-1,i-1) + vel(0,k,j-1,i) + vel(0,k,j,i-1)
                        + vel(0,k,j,i));
        Real v2 = 0.25*(vel(1,k,j-1,i-1) + vel(1,k,j-1,i) + vel(1,k,j,i-1)
                        + vel(1,k,j,i));
        ExternalField(pco->x1f(i), pco->x2f(j), b0x1, b0x2);
        emf.x3e(k,j,i) = -(v1*b0x2 - v2*b0x1);
      }
    }
  }
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void FaceUpdate(MeshBlock *pmb, const EdgeField &emf, Real dt, FaceField &b)
//! \brief b -= dt*curl(E) on the faces of the active cells and of the first ghost layer
//!        (the constrained-transport update, so div(b) is unchanged to round-off).

void FaceUpdate(MeshBlock *pmb, const EdgeField &emf, Real dt, FaceField &b) {
  Coordinates *pco = pmb->pcoord;
  const int g3 = pmb->pmy_mesh->f3 ? 1 : 0;
  const int il = pmb->is - 1, iu = pmb->ie + 1, jl = pmb->js - 1, ju = pmb->je + 1;
  const int kl = pmb->ks - g3, ku = pmb->ke + g3;
  for (int k=kl; k<=ku; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=il; i<=iu+1; ++i) {
        b.x1f(k,j,i) -= dt*((emf.x3e(k,j+1,i) - emf.x3e(k,j,i))/pco->dx2f(j)
                            - (emf.x2e(k+1,j,i) - emf.x2e(k,j,i))/pco->dx3f(k));
      }
    }
  }
  for (int k=kl; k<=ku; ++k) {
    for (int j=jl; j<=ju+1; ++j) {
      for (int i=il; i<=iu; ++i) {
        b.x2f(k,j,i) -= dt*((emf.x1e(k+1,j,i) - emf.x1e(k,j,i))/pco->dx3f(k)
                            - (emf.x3e(k,j,i+1) - emf.x3e(k,j,i))/pco->dx1f(i));
      }
    }
  }
  for (int k=kl; k<=ku+1; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=il; i<=iu; ++i) {
        b.x3f(k,j,i) -= dt*((emf.x2e(k,j,i+1) - emf.x2e(k,j,i))/pco->dx1f(i)
                            - (emf.x1e(k,j+1,i) - emf.x1e(k,j,i))/pco->dx2f(j));
      }
    }
  }
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void EdgeForce(MeshBlock *pmb, const FaceField &b, int ng, EdgeField &fe,
//!                    AthenaArray<Real> &fe3y)
//! \brief J x B0 on the edges of the active cells and of ng ghost layers
//!        (ng <= NGHOST-1), with the edge current J = curl(b). The current on an x1 (x2)
//!        edge points along x1 (x2), so J x B0 has only an x3 component there, stored in
//!        fe.x1e (fe.x2e). On an x3 edge, the x1 and x2 components are stored in fe.x3e
//!        and fe3y.

void EdgeForce(MeshBlock *pmb, const FaceField &b, int ng, EdgeField &fe,
               AthenaArray<Real> &fe3y) {
  Coordinates *pco = pmb->pcoord;
  const bool f3 = pmb->pmy_mesh->f3;
  const int g3 = f3 ? ng : 0;
  const int il = pmb->is - ng, iu = pmb->ie + ng, jl = pmb->js - ng, ju = pmb->je + ng;
  const int kl = pmb->ks - g3, ku = pmb->ke + g3;
  Real b0x1, b0x2;
  // x1 edges: J1 = d(b3)/dx2 - d(b2)/dx3, force J1*B0_2 along x3
  for (int k=kl; k<=ku+1; ++k) {
    for (int j=jl; j<=ju+1; ++j) {
      for (int i=il; i<=iu; ++i) {
        Real j1 = (b.x3f(k,j,i) - b.x3f(k,j-1,i))/pco->dx2v(j-1);
        if (f3) j1 -= (b.x2f(k,j,i) - b.x2f(k-1,j,i))/pco->dx3v(k-1);
        ExternalField(pco->x1v(i), pco->x2f(j), b0x1, b0x2);
        fe.x1e(k,j,i) = j1*b0x2;
      }
    }
  }
  // x2 edges: J2 = d(b1)/dx3 - d(b3)/dx1, force -J2*B0_1 along x3
  for (int k=kl; k<=ku+1; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=il; i<=iu+1; ++i) {
        Real j2 = -(b.x3f(k,j,i) - b.x3f(k,j,i-1))/pco->dx1v(i-1);
        if (f3) j2 += (b.x1f(k,j,i) - b.x1f(k-1,j,i))/pco->dx3v(k-1);
        ExternalField(pco->x1f(i), pco->x2v(j), b0x1, b0x2);
        fe.x2e(k,j,i) = -j2*b0x1;
      }
    }
  }
  // x3 edges: J3 = d(b2)/dx1 - d(b1)/dx2, force (-J3*B0_2, J3*B0_1) along (x1, x2)
  for (int k=kl; k<=ku; ++k) {
    for (int j=jl; j<=ju+1; ++j) {
      for (int i=il; i<=iu+1; ++i) {
        Real j3 = (b.x2f(k,j,i) - b.x2f(k,j,i-1))/pco->dx1v(i-1)
                  - (b.x1f(k,j,i) - b.x1f(k,j-1,i))/pco->dx2v(j-1);
        ExternalField(pco->x1f(i), pco->x2f(j), b0x1, b0x2);
        fe.x3e(k,j,i) = -j3*b0x2;
        fe3y(k,j,i) = j3*b0x1;
      }
    }
  }
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void Kick(MeshBlock *pmb, const EdgeField &fe, const AthenaArray<Real> &fe3y,
//!               Real dt, int ng, AthenaArray<Real> &vel)
//! \brief vel += dt*f/rho in the active cells and ng ghost layers (the edges of these
//!        cells must be set by EdgeForce() with at least the same ng). The force on a
//!        cell is the mean of J x B0 over its 4 edges along each direction, the
//!        transpose of the edge averages of v in EdgeEMF().

void Kick(MeshBlock *pmb, const EdgeField &fe, const AthenaArray<Real> &fe3y, Real dt,
          int ng, AthenaArray<Real> &vel) {
  const AthenaArray<Real> &w = pmb->phydro->w;
  const bool f3 = pmb->pmy_mesh->f3;
  const int g3 = f3 ? ng : 0;
  for (int k=pmb->ks-g3; k<=pmb->ke+g3; ++k) {
    // in 2D, the x1 and x2 edges at x3f(ks+1) hold the same values as at x3f(ks)
    const int kp = k + 1;
    for (int j=pmb->js-ng; j<=pmb->je+ng; ++j) {
      for (int i=pmb->is-ng; i<=pmb->ie+ng; ++i) {
        Real f1 = 0.25*(fe.x3e(k,j,i) + fe.x3e(k,j,i+1) + fe.x3e(k,j+1,i)
                        + fe.x3e(k,j+1,i+1));
        Real f2 = 0.25*(fe3y(k,j,i) + fe3y(k,j,i+1) + fe3y(k,j+1,i)
                        + fe3y(k,j+1,i+1));
        Real f3_cell = 0.25*(fe.x1e(k,j,i) + fe.x1e(k,j+1,i) + fe.x1e(kp,j,i)
                             + fe.x1e(kp,j+1,i))
                       + 0.25*(fe.x2e(k,j,i) + fe.x2e(k,j,i+1) + fe.x2e(kp,j,i)
                               + fe.x2e(kp,j,i+1));
        Real dt_rho = dt/w(IDN,k,j,i);
        vel(0,k,j,i) += dt_rho*f1;
        vel(1,k,j,i) += dt_rho*f2;
        vel(2,k,j,i) += dt_rho*f3_cell;
      }
    }
  }
  return;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceMagneticEnergy(MeshBlock *pmb, int k, int j, int i)
//! \brief Magnetic energy density of a cell from the face-centered field: each face
//!        counts half towards each of its two cells.

Real FaceMagneticEnergy(MeshBlock *pmb, int k, int j, int i) {
  const FaceField &b = pmb->pfield->b;
  return 0.25*(SQR(b.x1f(k,j,i)) + SQR(b.x1f(k,j,i+1)) + SQR(b.x2f(k,j,i))
               + SQR(b.x2f(k,j+1,i)) + SQR(b.x3f(k,j,i)) + SQR(b.x3f(k+1,j,i)));
}

//----------------------------------------------------------------------------------------
//! \fn Real FullFieldTimeStep(MeshBlock *pmb)
//! \brief Time step limit from the fast speed of the full field b + B0. The main time
//!        step only sees b, and the split step is explicit.

Real FullFieldTimeStep(MeshBlock *pmb) {
  Coordinates *pco = pmb->pcoord;
  const AthenaArray<Real> &w = pmb->phydro->w, &bcc = pmb->pfield->bcc;
  Real min_dt = std::numeric_limits<Real>::max();
  Real wi[NWAVE];
  for (int k=pmb->ks; k<=pmb->ke; ++k) {
    for (int j=pmb->js; j<=pmb->je; ++j) {
      for (int i=pmb->is; i<=pmb->ie; ++i) {
        Real b0x1, b0x2;
        ExternalField(pco->x1v(i), pco->x2v(j), b0x1, b0x2);
        Real bt1 = bcc(IB1,k,j,i) + b0x1, bt2 = bcc(IB2,k,j,i) + b0x2;
        Real bt3 = bcc(IB3,k,j,i);
        wi[IDN] = w(IDN,k,j,i);
        wi[IVX] = w(IVX,k,j,i);
        wi[IVY] = w(IVY,k,j,i);
        wi[IVZ] = w(IVZ,k,j,i);
        if (NON_BAROTROPIC_EOS) wi[IPR] = w(IPR,k,j,i);
        wi[IBY] = bt2;
        wi[IBZ] = bt3;
        Real cf = pmb->peos->FastMagnetosonicSpeed(wi, bt1);
        min_dt = std::min(min_dt, pco->dx1f(i)/(std::abs(wi[IVX]) + cf));
        wi[IBY] = bt3;
        wi[IBZ] = bt1;
        cf = pmb->peos->FastMagnetosonicSpeed(wi, bt2);
        min_dt = std::min(min_dt, pco->dx2f(j)/(std::abs(wi[IVY]) + cf));
        if (pmb->pmy_mesh->f3) {
          wi[IBY] = bt1;
          wi[IBZ] = bt2;
          cf = pmb->peos->FastMagnetosonicSpeed(wi, bt3);
          min_dt = std::min(min_dt, pco->dx3f(k)/(std::abs(wi[IVZ]) + cf));
        }
      }
    }
  }
  return pmb->pmy_mesh->cfl_number*min_dt;
}

//----------------------------------------------------------------------------------------
//! \fn Real SplitEnergy(MeshBlock *pmb, int iout)
//! \brief Total energy change made by the split step since t = 0 in this MeshBlock
//!        (iout = 0: cell-centered magnetic energy; iout = 1: face-centered).

Real SplitEnergy(MeshBlock *pmb, int iout) {
  return pmb->ruser_meshblock_data[0](iout);
}

//----------------------------------------------------------------------------------------
//! \fn Real DivBMax(MeshBlock *pmb, int iout)
//! \brief Maximum of |div b| times the smallest cell width over the active cells.

Real DivBMax(MeshBlock *pmb, int iout) {
  Coordinates *pco = pmb->pcoord;
  const FaceField &b = pmb->pfield->b;
  const bool f3 = pmb->pmy_mesh->f3;
  Real divb_max = 0.0;
  for (int k=pmb->ks; k<=pmb->ke; ++k) {
    for (int j=pmb->js; j<=pmb->je; ++j) {
      for (int i=pmb->is; i<=pmb->ie; ++i) {
        Real h = std::min(pco->dx1f(i), pco->dx2f(j));
        if (f3) h = std::min(h, pco->dx3f(k));
        Real divb = (b.x1f(k,j,i+1) - b.x1f(k,j,i))/pco->dx1f(i)
                    + (b.x2f(k,j+1,i) - b.x2f(k,j,i))/pco->dx2f(j)
                    + (b.x3f(k+1,j,i) - b.x3f(k,j,i))/pco->dx3f(k);
        divb_max = std::max(divb_max, std::abs(divb)*h);
      }
    }
  }
  return divb_max;
}

//----------------------------------------------------------------------------------------
//! \fn Real BMax(MeshBlock *pmb, int iout)
//! \brief Maximum of |b| (cell-centered evolved field) over the active cells.

Real BMax(MeshBlock *pmb, int iout) {
  const AthenaArray<Real> &bcc = pmb->pfield->bcc;
  Real b2_max = 0.0;
  for (int k=pmb->ks; k<=pmb->ke; ++k) {
    for (int j=pmb->js; j<=pmb->je; ++j) {
      for (int i=pmb->is; i<=pmb->ie; ++i) {
        b2_max = std::max(b2_max, SQR(bcc(IB1,k,j,i)) + SQR(bcc(IB2,k,j,i))
                                  + SQR(bcc(IB3,k,j,i)));
      }
    }
  }
  return std::sqrt(b2_max);
}
} // namespace
