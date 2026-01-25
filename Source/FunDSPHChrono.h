/*
 <DSPHCHRONOLIB> Copyright (c) 2025 by I. Martinez-Estevez. 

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

#include "TypesDef.h"
#include "JChronoData.h"
#include "DSPHChronoLib.h"

#include "chrono/core/ChVector3.h"
#include "chrono/core/ChQuaternion.h"
#include "chrono/solver/ChSolver.h"
#include "chrono/timestepper/ChTimestepper.h"

namespace chrono { 
  namespace fea { 
    class ChNodeFEAxyzrot; 
    class ChNodeFEAbase; 
  } 
}

#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <vector>
#include <memory>


/// Implements a set of functions for DSPH-Chrono.
namespace fdsch{
  tdouble3 QToEuler(chrono::ChQuaternion<> q);
  bool CheckForNaNs(const tdouble3 *v,const unsigned size);
  bool CheckForNaNs(const tfloat3 *v,const unsigned size);
  std::shared_ptr<chrono::fea::ChNodeFEAxyzrot> 
    GetFeaNodeByRef(const unsigned ref
                    ,const std::vector<std::shared_ptr<chrono::fea::ChNodeFEAbase>> feanodelist);
  std::shared_ptr<chrono::fea::ChNodeFEAxyzrot> 
    GetFeaNodeByRef(const unsigned ref
                    ,const std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>> feanodelist);
  tdouble3 *GetDouble3Array(const unsigned size);
  //==============================================================================
  /// Devuelve tdouble3 a partir de un ChVector3d.
  /// Returns a tdouble3 from a ChVector3d.
  //==============================================================================
  inline tdouble3 ChVecToDouble3(chrono::ChVector3d v){
    return TDouble3(v.x(),v.y(),v.z());
  }
  
  //==============================================================================
  /// Devuelve tfloat3 a partir de un ChVector3d.
  /// Returns a tfloat3 from a ChVector3d.
  //==============================================================================
  inline tfloat3 ChVecToFloat3(chrono::ChVector3d v){
    return TFloat3((float)v.x(),(float)v.y(),(float)v.z());
  }

  //==============================================================================
  /// Devuelve un ChVector3d a partir de un tdouble3.
  /// Returns a ChVector3d from a tdouble3.
  //==============================================================================
  inline chrono::ChVector3d Real3ToChVec(tdouble3 v){
    return chrono::ChVector3d(v.x,v.y,v.z);
  }

  //==============================================================================
  /// Devuelve un ChVector3d a partir de un tfloat3.
  /// Returns a ChVector3d from a tfloat3.
  //=============================================================================
  inline chrono::ChVector3d Real3ToChVec(tfloat3 v){
    return chrono::ChVector3d(v.x,v.y,v.z);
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
  //#ifndef DISABLE_CHRONO_OMP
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
  #ifndef DISABLE_CHRONO_OMP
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
      case JChronoData::TpSolverType::BB:      index=EnumToInt(chrono::ChSolver::Type::BARZILAIBORWEIN);  break;
      case JChronoData::TpSolverType::MINRES:  index=EnumToInt(chrono::ChSolver::Type::MINRES);           break;
    }
    
    return (index);
  }

  ////==============================================================================
  /////Returns the solver index in function of the execution mode
  ////==============================================================================
  inline int GetSolverChIxAuto(bool fea,JChronoData &chdata){
    int index=-1;
    if(fea){
      index=fdsch::EnumToInt(chrono::ChSolver::Type::MINRES);
      chdata.SetSolver(JChronoData::TpSolverType::MINRES);
    }
    else{
      index=fdsch::EnumToInt(chrono::ChSolver::Type::BARZILAIBORWEIN);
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
      case JChronoData::TpTStepperType::EULER_IL: index=fdsch::EnumToInt(chrono::ChTimestepper::Type::EULER_IMPLICIT_LINEARIZED); break;
      case JChronoData::TpTStepperType::HHT:      index=fdsch::EnumToInt(chrono::ChTimestepper::Type::HHT);                       break;
    }
    return (index);
  }
}
#endif


