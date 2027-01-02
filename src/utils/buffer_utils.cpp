//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file buffer_utils.cpp
//! \brief namespace containing buffer utilities.

// C headers

// C++ headers

// Athena++ headers
#include "../athena.hpp"
#include "../athena_arrays.hpp"
#include "buffer_utils.hpp"

namespace BufferUtility {
//----------------------------------------------------------------------------------------
//! \fn template <typename T> void PackData(const AthenaArray<T> &src, T *buf,
//!     int sn, int en, int sm, int em,
//!     int si, int ei, int sj, int ej, int sk, int ek, int &offset)
//! \brief pack a 5D AthenaArray into a one-dimensional buffer

template <typename T> void PackData(const AthenaArray<T> &src, T *buf,
         int sn, int en, int sm, int em,
         int si, int ei, int sj, int ej, int sk, int ek, int &offset) {
  int p = offset;
  if (sm == em && si == ei) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          buf[p++] = src(n,k,j,si,sm);
        }
      }
    }
  } else if (sm == em) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            buf[p++] = src(n,k,j,i,sm);
          }
        }
      }
    }
  } else if (em - sm == 1) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            for (int mm=0; mm<2; ++mm) {
              buf[p++] = src(n,k,j,i,sm+mm);
            }
          }
        }
      }
    }
  } else if (em - sm == 2) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            for (int mm=0; mm<3; ++mm) {
              buf[p++] = src(n,k,j,i,sm+mm);
            }
          }
        }
      }
    }
  } else if (em - sm == 3) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            for (int mm=0; mm<4; ++mm) {
              buf[p++] = src(n,k,j,i,sm+mm);
            }
          }
        }
      }
    }
  } else {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
#pragma omp simd linear(p)
            for (int m=sm; m<=em; ++m) {
              buf[p++] = src(n,k,j,i,m);
            }
          }
        }
      }
    }
  }
  offset = p;
}

//----------------------------------------------------------------------------------------
//! \fn template <typename T> void PackData(const AthenaArray<T> &src, T *buf,
//!     int sn, int en, int si, int ei, int sj, int ej, int sk, int ek, int &offset)
//! \brief pack a 4D AthenaArray into a one-dimensional buffer

template <typename T> void PackData(const AthenaArray<T> &src, T *buf,
         int sn, int en, int si, int ei, int sj, int ej, int sk, int ek, int &offset) {
  int p = offset;
  if (si == ei && sj == ej) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        buf[p++] = src(n,k,sj,si);
      }
    }
  } else if (si == ei) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          buf[p++] = src(n,k,j,si);
        }
      }
    }
  } else if (ei - si == 1) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int ii=0; ii<2; ++ii) {
            buf[p++] = src(n,k,j,si+ii);
          }
        }
      }
    }
  } else if (ei - si == 2) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int ii=0; ii<3; ++ii) {
            buf[p++] = src(n,k,j,si+ii);
          }
        }
      }
    }
  } else if (ei - si == 3) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int ii=0; ii<4; ++ii) {
            buf[p++] = src(n,k,j,si+ii);
          }
        }
      }
    }
  } else {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            buf[p++] = src(n,k,j,i);
          }
        }
      }
    }
  }
  offset = p;
}

//----------------------------------------------------------------------------------------
//! \fn template <typename T> void PackData(const AthenaArray<T> &src, T *buf,
//!                     int si, int ei, int sj, int ej, int sk, int ek, int &offset)
//! \brief pack a 3D AthenaArray into a one-dimensional buffer

template <typename T> void PackData(const AthenaArray<T> &src, T *buf,
                                    int si, int ei, int sj, int ej, int sk, int ek,
                                    int &offset) {
  int p = offset;
  if (si == ei && sj == ej) {
    for (int k=sk; k<=ek; ++k) {
      buf[p++] = src(k,sj,si);
    }
  } else if (si == ei) {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        buf[p++] = src(k,j,si);
      }
    }
  } else if (ei - si == 1) {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        for (int ii=0; ii<2; ++ii) {
          buf[p++] = src(k,j,si+ii);
        }
      }
    }
  } else if (ei - si == 2) {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        for (int ii=0; ii<3; ++ii) {
          buf[p++] = src(k,j,si+ii);
        }
      }
    }
  } else if (ei - si == 3) {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        for (int ii=0; ii<4; ++ii) {
          buf[p++] = src(k,j,si+ii);
        }
      }
    }
  } else {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        for (int i=si; i<=ei; ++i) {
          buf[p++] = src(k,j,i);
        }
      }
    }
  }
  offset = p;
}

//----------------------------------------------------------------------------------------
//! \fn template <typename T> void UnpackData(const T *buf, AthenaArray<T> &dst,
//!     int sn, int en, int sm, int em,
//!     int si, int ei, int sj, int ej, int sk, int ek, int &offset)
//! \brief unpack a one-dimensional buffer into a 5D AthenaArray

template <typename T> void UnpackData(const T *buf, AthenaArray<T> &dst,
         int sn, int en, int sm, int em,
         int si, int ei, int sj, int ej, int sk, int ek, int &offset) {
  int p = offset;
  if (sm == em && si == ei) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          dst(n,k,j,si,sm) = buf[p++];
        }
      }
    }
  } else if (sm == em) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            dst(n,k,j,i,sm) = buf[p++];
          }
        }
      }
    }
  } else if (em - sm == 1) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            for (int mm=0; mm<2; ++mm) {
              dst(n,k,j,i,sm+mm) = buf[p++];
            }
          }
        }
      }
    }
  } else if (em - sm == 2) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            for (int mm=0; mm<3; ++mm) {
              dst(n,k,j,i,sm+mm) = buf[p++];
            }
          }
        }
      }
    }
  } else if (em - sm == 3) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            for (int mm=0; mm<4; ++mm) {
              dst(n,k,j,i,sm+mm) = buf[p++];
            }
          }
        }
      }
    }
  } else {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
#pragma omp simd linear(p)
            for (int m=sm; m<=em; ++m) {
              dst(n,k,j,i,m) = buf[p++];
            }
          }
        }
      }
    }
  }
  offset = p;
}

//----------------------------------------------------------------------------------------
//! \fn template <typename T> void UnpackData(const T *buf, AthenaArray<T> &dst,
//!     int sn, int en, int si, int ei, int sj, int ej, int sk, int ek, int &offset)
//! \brief unpack a one-dimensional buffer into a 4D AthenaArray

template <typename T> void UnpackData(const T *buf, AthenaArray<T> &dst,
         int sn, int en, int si, int ei, int sj, int ej, int sk, int ek, int &offset) {
  int p = offset;
  if (si == ei && sj == ej) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        dst(n,k,sj,si) = buf[p++];
      }
    }
  } else if (si == ei) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          dst(n,k,j,si) = buf[p++];
        }
      }
    }
  } else if (ei - si == 1) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int ii=0; ii<2; ++ii) {
            dst(n,k,j,si+ii) = buf[p++];
          }
        }
      }
    }
  } else if (ei - si == 2) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int ii=0; ii<3; ++ii) {
            dst(n,k,j,si+ii) = buf[p++];
          }
        }
      }
    }
  } else if (ei - si == 3) {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int ii=0; ii<4; ++ii) {
            dst(n,k,j,si+ii) = buf[p++];
          }
        }
      }
    }
  } else {
    for (int n=sn; n<=en; ++n) {
      for (int k=sk; k<=ek; ++k) {
        for (int j=sj; j<=ej; ++j) {
          for (int i=si; i<=ei; ++i) {
            dst(n,k,j,i) = buf[p++];
          }
        }
      }
    }
  }
  offset = p;
}

//----------------------------------------------------------------------------------------
//! \fn template <typename T> void UnpackData(const T *buf, AthenaArray<T> &dst,
//!                       int si, int ei, int sj, int ej, int sk, int ek, int &offset)
//! \brief unpack a one-dimensional buffer into a 3D AthenaArray

template <typename T> void UnpackData(const T *buf, AthenaArray<T> &dst,
                           int si, int ei, int sj, int ej, int sk, int ek, int &offset) {
  int p = offset;
  if (si == ei && sj == ej) {
    for (int k=sk; k<=ek; ++k) {
      dst(k,sj,si) = buf[p++];
    }
  } else if (si == ei) {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        dst(k,j,si) = buf[p++];
      }
    }
  } else if (ei - si == 1) {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        for (int ii=0; ii<2; ++ii) {
          dst(k,j,si+ii) = buf[p++];
        }
      }
    }
  } else if (ei - si == 2) {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        for (int ii=0; ii<3; ++ii) {
          dst(k,j,si+ii) = buf[p++];
        }
      }
    }
  } else if (ei - si == 3) {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        for (int ii=0; ii<4; ++ii) {
          dst(k,j,si+ii) = buf[p++];
        }
      }
    }
  } else {
    for (int k=sk; k<=ek; ++k) {
      for (int j=sj; j<=ej; ++j) {
        for (int i=si; i<=ei; ++i) {
          dst(k,j,i) = buf[p++];
        }
      }
    }
  }
  offset = p;
}

// provide explicit instantiation definitions (C++03) to allow the template definitions to
// exist outside of header file (non-inline), but still provide the requisite instances
// for other TUs during linking time (~13x files include "buffer_utils.hpp")

// 13x files include buffer_utils.hpp
template void UnpackData<Real>(const Real *, AthenaArray<Real> &,
                               int, int, int, int, int, int, int, int, int, int, int &);
template void UnpackData<Real>(const Real *, AthenaArray<Real> &,
                               int, int, int, int, int, int, int, int, int &);
template void UnpackData<Real>(const Real *, AthenaArray<Real> &,
                               int, int, int, int, int, int, int &);

template void PackData<Real>(const AthenaArray<Real> &, Real *,
                             int, int, int, int, int, int, int, int, int, int, int &);
template void PackData<Real>(const AthenaArray<Real> &, Real *,
                             int, int, int, int, int, int, int, int, int &);
template void PackData<Real>(const AthenaArray<Real> &, Real *,
                             int, int, int, int, int, int, int &);

} // end namespace BufferUtility
