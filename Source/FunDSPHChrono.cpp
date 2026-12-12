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

/// \file FunDSPHChrono.cpp \brief Implements geometry functions for DSPH-Chrono.

#include "FunDSPHChrono.h"
#include "Functions.h"

#include "chrono/fea/ChNodeFEAbase.h"
#include "chrono/fea/ChNodeFEAxyzrot.h"
#include "chrono/physics/ChBodyEasy.h"

#include <cstdio>
#include <climits>
#include <algorithm>
#include <fstream>
#include <sstream>

namespace fdsch{
  //==============================================================================
  // Convierte un cuaternion a angulos de euler.
  // Converts a quaternion in euler-angles.
  //==========================================================================
  tdouble3 QToEuler(::chrono::ChQuaternion<> q){
    tdouble3 euler;
    const double sq0=q.e0()*q.e0();
    const double sq1=q.e1()*q.e1();
    const double sq2=q.e2()*q.e2();
    const double sq3=q.e3()*q.e3();

    euler.x=+atan2(2*(q.e2()*q.e3()+q.e0()*q.e1()),sq3-sq2-sq1+sq0);//- roll
    euler.y=-asin (2*(q.e1()*q.e3()-q.e0()*q.e2()));                //- pitch
    euler.z=+atan2(2*(q.e1()*q.e2()+q.e3()*q.e0()),sq1+sq0-sq3-sq2);//- yaw
  
    if(std::isnan(euler.y))euler.y=(-90*PI/180);//-Avoid the limitation of euler-angles

    return (euler);
  }

  //==============================================================================
  // Comprueba si hay Not-A-Number en un array de tdouble3.
  // Check if there are Not-A-Number in a tdouble3 array.
  //==============================================================================
  bool CheckForNaNs(const tdouble3 *v,const unsigned size){
    bool err=false;
    for(unsigned c=0;c<size && !err;c++){
      tdouble3 val=v[c];
      if(std::isnan(val.x) || std::isnan(val.y) || std::isnan(val.z))
        err=true;
    }
    return (err);
  }
  
  //==============================================================================
  // Comprueba si hay Not-A-Number en un array de tfloat3.
  // Check if there are Not-A-Number in a tfloat3 array.
  //==============================================================================
  bool CheckForNaNs(const tfloat3 *v,const unsigned size){
    bool err=false;
    for(unsigned c=0;c<size && !err;c++){
      tfloat3 val=v[c];
      if(std::isnan(val.x) || std::isnan(val.y) || std::isnan(val.z))
        err=true;
    }
    return (err);
  }

  //==============================================================================
  /// Return the required node
  //==============================================================================
  std::shared_ptr<::chrono::fea::ChNodeFEAxyzrot> GetFeaNodeByRef(const unsigned ref
  ,const std::vector<std::shared_ptr<::chrono::fea::ChNodeFEAbase>> feanodelist){
    const unsigned count=(unsigned)feanodelist.size();
    std::shared_ptr<::chrono::fea::ChNodeFEAxyzrot> chnode=NULL;
    for(unsigned cn=0;cn<count && !chnode;cn++)
      if(ref==feanodelist[cn]->GetRef())
        chnode=std::dynamic_pointer_cast<::chrono::fea::ChNodeFEAxyzrot>(feanodelist[cn]);
    return(chnode);
  }

  //==============================================================================
  /// Return the required node
  //==============================================================================
  std::shared_ptr<::chrono::fea::ChNodeFEAxyzrot> GetFeaNodeByRef(const unsigned ref,const std::vector<std::shared_ptr<::chrono::fea::ChNodeFEAxyzrot>> feanodelist){
    const unsigned count=(unsigned)feanodelist.size();
    std::shared_ptr<::chrono::fea::ChNodeFEAxyzrot> chnode=NULL;
    for(unsigned cn=0;cn<count && !chnode;cn++)
      if(ref==feanodelist[cn]->GetRef())
        chnode=std::dynamic_pointer_cast<::chrono::fea::ChNodeFEAxyzrot>(feanodelist[cn]);
    if(!chnode)fun::Run_ExceptioonFun(fun::PrintStr("FeaNode ref=%d does not exist.",ref));  
    return(chnode);
  }
  
  //==============================================================================
  /// Return an array of tdouble3 with the required size.
  //==============================================================================
  tdouble3 * GetDouble3Array(const unsigned size){
    tdouble3 *arr=new tdouble3[size];
    memset(arr,0,sizeof(tdouble3)*size);
    return arr;
  }

  //==============================================================================
  /// Creates a Chrono rigid body for mesh-based DSPH geometries.
  /// In Multicore, triangle-mesh contact is converted to convex contact shells
  /// because dynamic triangle mesh collisions are not robust in that backend.
  //==============================================================================
  std::shared_ptr<::chrono::ChBodyAuxRef> CreateRigidMeshBody(const std::string& objname
    ,double density,bool collide,std::shared_ptr<::chrono::ChContactMaterial> material
    ,double collisioncoef){
    return std::make_shared<::chrono::ChBodyEasyMesh>(objname.c_str(),density,false,false
                                                     ,collide,material,collisioncoef);
  }

  //==============================================================================
  /// Builds a frame rotation whose local Z axis matches the requested hinge axis.
  //==============================================================================
  ::chrono::ChQuaternion<> HingeRotFromZAxis(const tdouble3 &axis){
    const double m=sqrt(axis.x*axis.x+axis.y*axis.y+axis.z*axis.z);
    if(!m)fun::Run_ExceptioonFun("Hinge rotation vector cannot be zero.");
    const tdouble3 a=TDouble3(axis.x/m,axis.y/m,axis.z/m);
    const double z=std::max(-1.0,std::min(1.0,a.z));
    if(z>1.0-1e-12)return ::chrono::QUNIT;
    if(z<-1.0+1e-12)return ::chrono::QuatFromAngleAxis(acos(-1.0), ::chrono::ChVector3d(1,0,0));
    ::chrono::ChVector3d rotvec(-a.y,a.x,0);
    rotvec.Normalize();
    return ::chrono::QuatFromAngleAxis(acos(z),rotvec);
  }
}
