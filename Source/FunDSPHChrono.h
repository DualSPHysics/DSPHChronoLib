/*
 <DSPHCHRONOLIB> Copyright (c) 2026 by I. Martinez Estevez et al. (see https://doi.org/10.1016/j.cpc.2022.108581). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

 This file is part of DSPHChronoLib. 

 DSPHChronoLib is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
 as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.

 DSPHChronoLib is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

 You should have received a copy of the GNU Lesser General Public License along with DSPHChronoLib. If not, see <http://www.gnu.org/licenses/>. 
*/

//:#############################################################################
//:# Descripcion:
//:# =============
//:# Conjunto de funciones tipicas para utilizar en el acpolamiento DSPH-Chrono.
//:#
//:# Cambios:
//:# =========
//:# - Implementacion del namespace. (29-06-2021)
//:#############################################################################

/// \file FunDSPHChrono.h \brief Declares functions for DSPH-Chrono.

#ifndef _FunDSPHChrono_
#define _FunDSPHChrono_

#include "chrono/core/ChVector3.h"
#include "chrono/core/ChQuaternion.h"
#include "chrono/physics/ChSystem.h"
#include "chrono/collision/ChCollisionSystem.h"
#include "chrono/physics/ChBodyAuxRef.h"
#include "chrono/physics/ChContactMaterial.h"
#include "chrono/solver/ChSolver.h"
#include "chrono/timestepper/ChTimestepper.h"

//-------- Solver dependencies ---------
#include "chrono/solver/ChSolverBB.h"
#include "chrono/solver/ChIterativeSolverLS.h"

#include "chrono/fea/ChNodeFEAbase.h"
#include "chrono/fea/ChNodeFEAxyzrot.h"

#include "TypesDef.h"
#include "JChronoData.h"

#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <vector>
#include <memory>
#include <type_traits>

struct StObjFace{
  std::vector<unsigned> Verts;
};

/// Implements a set of functions for DSPH-Chrono.
namespace fdsch{
  tdouble3 QToEuler(::chrono::ChQuaternion<> q);
  bool CheckForNaNs(const tdouble3 *v,const unsigned size);
  bool CheckForNaNs(const tfloat3 *v,const unsigned size);
  std::shared_ptr<::chrono::fea::ChNodeFEAxyzrot> 
    GetFeaNodeByRef(const unsigned ref
                    ,const std::vector<std::shared_ptr<::chrono::fea::ChNodeFEAbase>> feanodelist);
  std::shared_ptr<::chrono::fea::ChNodeFEAxyzrot> 
    GetFeaNodeByRef(const unsigned ref
                    ,const std::vector<std::shared_ptr<::chrono::fea::ChNodeFEAxyzrot>> feanodelist);
  tdouble3 *GetDouble3Array(const unsigned size);
  //==============================================================================
  /// Devuelve tdouble3 a partir de un ChVector3d.
  /// Returns a tdouble3 from a ChVector3d.
  //==============================================================================
  inline tdouble3 ChVecToDouble3(::chrono::ChVector3d v){
    return TDouble3(v.x(),v.y(),v.z());
  }
  
  //==============================================================================
  /// Devuelve tfloat3 a partir de un ChVector3d.
  /// Returns a tfloat3 from a ChVector3d.
  //==============================================================================
  inline tfloat3 ChVecToFloat3(::chrono::ChVector3d v){
    return TFloat3((float)v.x(),(float)v.y(),(float)v.z());
  }

  //==============================================================================
  /// Devuelve un ChVector3d a partir de un tdouble3.
  /// Returns a ChVector3d from a tdouble3.
  //==============================================================================
  inline ::chrono::ChVector3d Real3ToChVec(tdouble3 v){
    return ::chrono::ChVector3d(v.x,v.y,v.z);
  }

  //==============================================================================
  /// Devuelve un ChVector3d a partir de un tfloat3.
  /// Returns a ChVector3d from a tfloat3.
  //=============================================================================
  inline ::chrono::ChVector3d Real3ToChVec(tfloat3 v){
    return ::chrono::ChVector3d(v.x,v.y,v.z);
  }

  //==============================================================================
  /// Devuelve vector unitario valido del vector or (0,0,0).
  /// Returns a valid unit vector of the vector or (0,0,0).
  //==============================================================================
  inline tdouble3 VecUnitary(const tdouble3 &v){
    const double m=sqrt(v.x*v.x+v.y*v.y+v.z*v.z);
    return(m? TDouble3(v.x/m,v.y/m,v.z/m): v);
  }

  //==============================================================================
  /// Explicit conversion of scoped enumeration to int (e.g. for streaming).
  //==============================================================================
  template <typename Enumeration>
  inline auto EnumToInt(Enumeration const value) -> typename std::underlying_type<Enumeration>::type {
    return static_cast<typename std::underlying_type<Enumeration>::type>(value);
  }

  //==============================================================================
  ///Returns the solver index in function of the execution mode
  //==============================================================================
  //inline int GetSolverChIx(bool multicore,unsigned fea){
  //  int index=-1;
  //  if(!multicore){
  //    if(fea) index=fdsch::EnumToInt(ChSolver::Type::MINRES);
  //    else    index=fdsch::EnumToInt(ChSolver::Type::BARZILAIBORWEIN);
  //  }
  //#ifndef DISABLE_CHRONO_MULTICORE
  //  else    index=EnumToInt(SolverType::BB);      break;
  //#endif
  //  return (index);
  //}

  //==============================================================================
  ///Returns the solver index in function of the execution mode
  //==============================================================================
  inline int GetSolverDsIx(bool multicore,unsigned fea){
    int index=-1;
    if(!multicore){
      if(fea) index=JChronoData::TpSolverType::MINRES;
      else    index=JChronoData::TpSolverType::BB;
    }
  #ifndef DISABLE_CHRONO_MULTICORE
    else      index=JChronoData::TpSolverType::MINRES;
  #endif
    return (index);
  }

  ////==============================================================================
  /////Returns the solver index in function of the XML
  ////==============================================================================
  inline int GetSolverChIx(bool fea,unsigned value){
    int index=-1;
    switch(value){
      case JChronoData::TpSolverType::BB:      index=EnumToInt(::chrono::ChSolver::Type::BARZILAIBORWEIN);  break;
      case JChronoData::TpSolverType::MINRES:  index=EnumToInt(::chrono::ChSolver::Type::MINRES);           break;
    }
    
    return (index);
  }

  ////==============================================================================
  /////Returns the solver index in function of the execution mode
  ////==============================================================================
  inline int GetSolverChIxAuto(bool fea,JChronoData &chdata){
    int index=-1;
    if(fea){
      index=fdsch::EnumToInt(::chrono::ChSolver::Type::MINRES);
      chdata.SetSolver(JChronoData::TpSolverType::MINRES);
    }
    else{
      index=fdsch::EnumToInt(::chrono::ChSolver::Type::BARZILAIBORWEIN);
      chdata.SetSolver(JChronoData::TpSolverType::BB);
    }
    return (index);
  }

  //==============================================================================
  ///Returns the time stepper index in function of the execution mode
  //==============================================================================
  inline int GetTimeStepperIndex(unsigned value){
    int index=-1;
    switch(value){
      case JChronoData::TpTStepperType::EULER_IL: index=fdsch::EnumToInt(::chrono::ChTimestepper::Type::EULER_IMPLICIT_LINEARIZED); break;
      case JChronoData::TpTStepperType::HHT:      index=fdsch::EnumToInt(::chrono::ChTimestepper::Type::HHT);                       break;
    }
    return (index);
  }
  //==============================================================================
  /// Converts the DSPHChronoLib collision system enum to Chrono enum.
  //==============================================================================
  inline ::chrono::ChCollisionSystem::Type GetChronoCollisionSystem(unsigned value){
    switch(value){
      case JChronoData::TpCollisionSystem::BULLET:     return ::chrono::ChCollisionSystem::Type::BULLET;
      case JChronoData::TpCollisionSystem::MULTICORE:  return ::chrono::ChCollisionSystem::Type::MULTICORE;
    }
    return ::chrono::ChCollisionSystem::Type::BULLET;
  }

  //==============================================================================
  /// Creates the Chrono solver selected by XML/facade configuration.
  //==============================================================================
  inline std::shared_ptr<::chrono::ChSolver> CreateChronoSolver(int solverix){
    if(solverix==fdsch::EnumToInt(::chrono::ChSolver::Type::BARZILAIBORWEIN))return std::make_shared<::chrono::ChSolverBB>();
    if(solverix==fdsch::EnumToInt(::chrono::ChSolver::Type::MINRES))         return std::make_shared<::chrono::ChSolverMINRES>();
    return std::shared_ptr<::chrono::ChSolver>();
  }

  //==============================================================================
  /// Converts the DSPHChronoLib timestepper index to Chrono enum.
  //==============================================================================
  inline ::chrono::ChTimestepper::Type GetChronoTimestepper(int timestepperix){
    if(timestepperix==fdsch::EnumToInt(::chrono::ChTimestepper::Type::HHT))return ::chrono::ChTimestepper::Type::HHT;
    return ::chrono::ChTimestepper::Type::EULER_IMPLICIT_LINEARIZED;
  }

  //==============================================================================
  /// Helper equivalent to the C++14 unique_ptr factory, kept C++11-compatible.
  //==============================================================================
  template<class T>
  inline std::unique_ptr<T> MakeUniqueCopy(const T& value){
    return std::unique_ptr<T>(new T(value));
  }

  //==============================================================================
  /// Returns a positive collision length based on the configured particle size and collision parameters.
  //==============================================================================
  inline double PositiveCollisionLength(const JChronoData& chdata){
    double length=chdata.GetDp()*chdata.GetCollisionDp();
    if(!(length>0.0)) length=chdata.GetDp()*0.05;
    if(!(length>0.0)) length=1e-9;
    return length;
  }

  //==============================================================================
  /// Returns a safe number of threads for Chrono, considering the requested value
  /// and the maximum available OpenMP threads.
  //==============================================================================
  inline int SafeChronoThreadCount(int requested){
    int maxthreads=1;
  #ifdef _OPENMP
    maxthreads=omp_get_max_threads();
  #endif
    if(maxthreads<1)maxthreads=1;
    if(requested<1)return 1;
    if(requested>maxthreads){
      printf("DSPHChronoLib warning: requested OMP threads (%d) exceeds available OpenMP threads (%d). Using %d.\n"
             ,requested,maxthreads,maxthreads);
      fflush(stdout);
      return maxthreads;
    }
    return requested;
  }

  //==============================================================================
  /// Creates a Chrono rigid body for mesh-based DSPH geometries.
  //==============================================================================
  std::shared_ptr<::chrono::ChBodyAuxRef> CreateRigidMeshBody(const std::string& objname
    ,double density,bool collide,std::shared_ptr<::chrono::ChContactMaterial> material
    ,double collisioncoef);

  //==============================================================================
  /// Builds a frame rotation whose local Z axis matches the requested hinge axis.
  //==============================================================================
  ::chrono::ChQuaternion<> HingeRotFromZAxis(const tdouble3& axis);
}
#endif