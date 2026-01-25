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

/// \file DSPHChronoLib.cpp \brief Implements the class \ref DSPHChronoLib.

#include "DSPHChronoLib.h"
#include "Functions.h"
#include "FunDSPHChrono.h"

#include "chrono/fea/ChContactSurface.h"

#ifndef DISABLE_CHRONO_OMP
#define DISABLE_CHRONO_OMP
#endif
#ifndef DISABLE_CHRONO_GPU
#define DISABLE_CHRONO_GPU
#endif

//==============================================================================
#ifndef DISABLE_CHRONO_OMP
#include "chrono_multicore/physics/ChSystemMulticore.h"
#else
#include "chrono/physics/ChSystem.h"
#endif

//-------- Physics dependencies ---------
#include "chrono/physics/ChBodyEasy.h"
#include "chrono/physics/ChSystemNSC.h"
#include "chrono/physics/ChSystemSMC.h"
#include "chrono/physics/ChContactMaterialNSC.h"
#include "chrono/solver/ChSolver.h"

//<vs_chronofea_ini>
//-------- FEA dependencies --------------
#include "chrono/fea/ChContactSurface.h"          //-Collisions mesh-mesh
#include "chrono/fea/ChContactSurfaceNodeCloud.h" //-Collisions mesh-rigid bodies
#include "chrono/fea/ChContactSurfaceMesh.h"      //-Collisions mesh-rigid bodies
//<vs_chronofea_end>

//-------- Irrlicht dependencies ---------
#ifdef _IRRLICHT_MODULE //Irrlicht module to visualize the chrono objects
#include "chrono_irrlicht/ChIrrApp.h" 
#endif
//-------- Core dependencies ---------
#include "chrono/core/ChVector3.h"

#include <cmath>
#include <string>
#include <fstream>
#include <memory.h>

//From chrono utils
#include "chrono/ChConfig.h"
#include "chrono/utils/ChUtilsCreators.h"
#include "chrono/utils/ChUtilsInputOutput.h"

//<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
#include "FeaBeams.h"
#else
#include "FeaBeamsUndef.h"
#endif //!DISABLE_CHRONO_FEA
//<vs_chronofea_end>

//-Use the namespace of Chrono.
using namespace ::chrono;
using namespace ::chrono::fea;

//-------------------------------------------------------------------------------------
/// ------------------------------DSPHChronoLib----------------------------------------
//-------------------------------------------------------------------------------------
static std::string ChVersion() {
  //-Get Chrono version
  std::string chver = CHRONO_VERSION; //<CHRONO_VERSION (major.minor.patch) is defined in ChConfig.h
  //-Remove the last character if it is a dot
  if (chver.size()>0 && chver[chver.size()-1]=='.')chver.erase(chver.size()-1);
  return chver;
}

//==============================================================================
/// Constructor
//==============================================================================
DSPHChronoLib::DSPHChronoLib(const JChronoData &chdata)
  : DsphChVersion("v9.0.26"),DsphChDate("08-10-2025")
   ,DsphVersion("v5.4.366"),ChronoVersion(ChVersion()+".14")
   ,ClassName("DSPHChronoLib") {
	Reset();
  //-Set path to Chrono data directory.
  SetChronoDataPath(CHRONO_DATA_DIR);
  DG=false;
  ChData=chdata;
  OmpThreads=chdata.GetOmpThreads();
  //MaxIter=chdata.GetMaxIter();
  UseSMC=chdata.GetContactMethod()==JChronoData::SMC?true:false;
#ifndef DISABLE_CHRONO_FEA
  UseFEA=chdata.GetUseFEA();
#endif //!DISABLE_CHRONO_FEA
  UseOmp=(OmpThreads<=1?false:true); //If UseOmp=true && OmpThreads<=1 throws a segmentation fault
  //-Config JChronoData
  ChData.SetExecMode(UseOmp?"Multi Core":"Single Core");
  //-Set index solver
  SolverIx=fdsch::GetSolverChIxAuto(UseFEA,ChData);
  TimeStepperIx=fdsch::GetTimeStepperIndex(chdata.GetTimeStepper());
#ifndef DISABLE_CHRONO_FEA
  if(UseFEA)FeaBeamsObj=new FeaBeams();
#endif //!DISABLE_CHRONO_FEA
}

//==============================================================================
/// Initialisation of variables
//==============================================================================
void DSPHChronoLib::Reset(){
  FeaBeamsObj=NULL;
  UseFEA=UseSMC=UseOmp=false;
  OmpThreads=1;
  CollisionCoef=0;
  SolverIx=0;
  TimeStepperIx=0;
}

//==============================================================================
/// Shows license
//==============================================================================
void DSPHChronoLib::PrintLicense()const{
  printf("%s",GetLicense().c_str());
}

//==============================================================================
/// Gets license
//==============================================================================
std::string DSPHChronoLib::GetLicense()const{
  std::string tx="";
  tx = tx + "\n <" + fun::StrUpper("DSPHCHRONOLIB") + "> Copyright (c) 2025 by ";
  tx=tx+"\n I. Martinez-Estevez.\n";
  tx=tx+"\n EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.\n";
  tx=tx+"\n DSPHChronoLib is free software: you can redistribute it and/or"; 
  tx=tx+"\n modify it under the terms of the GNU Lesser General Public License";
  tx=tx+"\n as published by the Free Software Foundation, either version 2.1 of"; 
  tx=tx+"\n the License, or (at your option) any later version.\n"; 
  tx=tx+"\n DSPHChronoLib is distributed in the hope that it will be useful,"; 
  tx=tx+"\n but WITHOUT ANY WARRANTY; without even the implied warranty of"; 
  tx=tx+"\n MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the"; 
  tx=tx+"\n GNU Lesser General Public License for more details.\n";
  tx=tx+"\n You should have received a copy of the GNU Lesser General Public License"; 
  tx=tx+"\n along with DSPHChronoLib. If not, see <http://www.gnu.org/licenses/>.\n";
  tx=tx+"\n Properly cite the use of this coupling (Martinez-Estevez et al., 2023) (https://doi.org/10.1016/j.cpc.2022.108581).\n\n";

  std::string appname="\n DSPHChronoLib "+DsphChVersion+" ("+DsphChDate+")\n";
  std::string appnamesub=fun::StrFillEnd("","=",unsigned(appname.size())+1);
  tx=tx+appname+appnamesub;
  return(tx);
}

//==============================================================================
/// Loads floating data to calculate coupling with Chrono.
//==============================================================================
bool DSPHChronoLib::SetFtData(word mkbound,const tfloat3 &face,const tfloat3 &fomegaace){
  if(RunState!=TpRunState::RSTATE_Loading){
    for(unsigned cb=0; cb<ChData.GetBodyCount(); cb++)if(ChData.GetBody(cb)->Type==JChBody::TpBody::BD_Floating){
      ((JChBodyFloating *)ChData.GetBody(cb))->ResetInputData();
    }
    RunState=TpRunState::RSTATE_Loading;
  }
  JChBodyFloating *body=(JChBodyFloating*)ChData.GetBodyFloating(mkbound);
  if(body)body->SetInputData(face,fomegaace);
  return(body!=NULL);
}

//==============================================================================
/// Loads imposed velocity for floating to calculate coupling with Chrono.
//==============================================================================
bool DSPHChronoLib::SetFtDataVel(word mkbound,const tfloat3 &vlin,const tfloat3 &vang){
  JChBodyFloating *body=(JChBodyFloating*)ChData.GetBodyFloating(mkbound);
  if(body)body->SetInputDataVel(vlin,vang);
  return(body!=NULL);
}

//==============================================================================
/// Obtains floating data from coupling with Chrono.
//==============================================================================
bool DSPHChronoLib::GetFtData(word mkbound,tdouble3 &fcenter,tfloat3 &fvel,tfloat3 &fomega)const {
  const JChBodyFloating *body=(RunState==TpRunState::RSTATE_Results?ChData.GetBodyFloating(mkbound):NULL);
  if(body){
    fcenter=body->GetOutputCenter();
    fvel=body->GetOutputVel();
    fomega=body->GetOutputOmega();
  }
  return(body!=NULL);
}

//==============================================================================
/// Loads motion data to calculate coupling with Chrono.
//==============================================================================
bool DSPHChronoLib::SetMovingData(word mkbound,bool simple,const tdouble3 &msimple,const tmatrix4d &mmatrix,double stepdt){
  JChBodyMoving *body=(JChBodyMoving*)ChData.GetBodyMoving(mkbound);
  if(body){
    if(simple)body->SetMotionSimple(stepdt,msimple);
    else body->SetMotionMatrix(stepdt,mmatrix);
  }
  return(body!=NULL);
}

//==============================================================================
  /// Adds the material properties to a object to enable collisions
//==============================================================================
std::shared_ptr<ChContactMaterial> DSPHChronoLib::ConfigSurfaceBody(const JChBody &body){
  //Need to define material properties
  if(UseSMC){ //SMooth Contacts
    auto material=std::make_shared<ChContactMaterialSMC>();
    material->SetYoungModulus(body.GetYoung());
    material->SetPoissonRatio(body.GetPoisson());
    material->SetSlidingFriction(body.GetKfric());
    material->SetStaticFriction(body.GetSfric());
    material->SetRestitution(body.GetRestitu());
    material->SetImposeFric(body.GetImposeFric());
    material->SetAdhesion(0);
    return material;
  }
  else {//Non Smooth Contacts
    auto material=std::make_shared<ChContactMaterialNSC>();
    material->SetSlidingFriction(body.GetKfric());
    material->SetStaticFriction(body.GetSfric());
    material->SetRestitution(body.GetRestitu());
    material->SetImposeFric(body.GetImposeFric());
    return material;
  }
}

//<vs_chronofea_ini>
//==============================================================================
/// Configure the contact method using ChContactMaterialMesh of ChContactMaterialNodeCloud
//==============================================================================
void DSPHChronoLib::ConfigContactMethod(JChBodyFEA::TpCollisionFEA tp,std::shared_ptr<ChContactMaterial> mat
    ,std::shared_ptr<ChMesh> mesh,double radius){
  //-The material and mesh of the beam.
  switch(tp){    
    case JChBodyFEA::JChBodyFEA::TpCollisionFEA::Mesh_RigidBody:{ //-For collisions mesh-rigid bodies
      const double overlap=(!radius?CollisionCoef:radius);
      auto contactsurf=std::make_shared<ChContactSurfaceNodeCloud>(mat); 
      mesh->AddContactSurface(contactsurf);
      contactsurf->AddAllNodes(*mesh,overlap);
      //TODO: Add collision overlapping 1-dp for end nodes and raduis for the others
    }break;
    case JChBodyFEA::TpCollisionFEA::Mesh_Mesh:{  //-For collisions mesh-mesh
      auto contactsurf=std::make_shared<ChContactSurfaceMesh>(mat);
      mesh->AddContactSurface(contactsurf);
      contactsurf->AddFacesFromBoundary(*mesh,CollisionCoef);
    }break;
    default: fun::Run_ExceptioonFun(fun::PrintStr("The contact method is not allowed."));
  }
}
 
//<vs_chronofea_ini>
  #ifndef DISABLE_CHRONO_FEA
//==============================================================================
/// Creates a body FEA and add it to the system
//==============================================================================
void DSPHChronoLib::ConfigureBodyFEA(const JChBody* body,const double dp) {
	JChBodyFEA *bodyFEA=(JChBodyFEA*)body;
  const std::string tx=fun::PrintStr("%s element is not allowed yet.",bodyFEA->TypeFEAToStr().c_str());
  FeaBeamsObj->AddFeaBeam(bodyFEA,Simulate2D,dp);
}
#endif
//<vs_chronofea_end>

//==============================================================================
/// Adds the initial velocity.
//==============================================================================
void DSPHChronoLib::ApplyInitialVel(const JChBody &body,ChBody *chbody){
  //-Loads initial velocities
  const tfloat3 vlinini=body.GetLinearVelini();
  const tfloat3 vangini=body.GetAngularVelini();

  //-Apply initial linear velocity
  if(vlinini!=TFloat3(0)) chbody->SetPosDt(ChVector3d(vlinini.x,vlinini.y,vlinini.z));
  //-Apply initial angular velocity
  if(vangini!=TFloat3(0)) chbody->SetAngVelLocal(ChVector3d(vangini.x,vangini.y,vangini.z));
}

//==============================================================================
/// Adds the imposed velocity.
//==============================================================================
void DSPHChronoLib::ApplyImposedVel(const JChBodyFloating &body,ChBody *chbody){
  //-Loads velocities
  const tfloat3 vlin=body.GetInputLinearVel();
  const tfloat3 vang=body.GetInputAngularVel();

  //-Apply linear velocity
  if(vlin!=TFloat3(FLT_MAX)){
    const ChVector3d vlin0=chbody->GetPosDt();
    chbody->SetPosDt(ChVector3d((vlin.x!=FLT_MAX?vlin.x:vlin0.x()),(vlin.y!=FLT_MAX?vlin.y:vlin0.y()),(vlin.z!=FLT_MAX?vlin.z:vlin0.z())));
  }
  //-Apply angular velocity
  if(vang!=TFloat3(FLT_MAX)){
    const ChVector3d vang0=chbody->GetAngVelLocal();
    chbody->SetAngVelLocal(ChVector3d((vang.x!=FLT_MAX?vang.x:vang0.x()),(vang.y!=FLT_MAX?vang.y:vang0.y()),(vang.z!=FLT_MAX?vang.z:vang0.z())));
  }
}

//==============================================================================
/// Configures the the force actuators for link-lock formulation.
//==============================================================================
void DSPHChronoLib::ConfigForceActuator(const JChLinkLock *link,ChLinkForce *lforce,ChLinkForce *rforce){
  if(!lforce)lforce=new ChLinkForce;
  if(!rforce)rforce=new ChLinkForce;

  //-Linear forces
  if (link->GetUseLinConst()){
    lforce->SetActive(true);
    lforce->SetSpringCoefficient(link->GetLinStiffness()); // Linear stiffness, to set, in [N/m]
    lforce->SetDampingCoefficient(link->GetLinDamping());  // Linear damping, to set, in [-]
  }else {
    lforce->SetActive(false);
    lforce=NULL;
   }

  //-Torsional forces
  if (link->GetUseRotConst()){
    rforce->SetActive(true);
    rforce->SetSpringCoefficient(link->GetStiffness()); // Torsional stiffness, to set, in [N*m/rad]
    rforce->SetDampingCoefficient(link->GetDamping());  // Torsional damping, to set, in [N*m*s/rad]
  }else{
    rforce->SetActive(false);
    rforce=NULL;
   }
}