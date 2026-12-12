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

/// \file DSPHChronoLib.cpp \brief Implements the class \ref DSPHChronoLib.

#include "DSPHChronoLib.h"
#include "Functions.h"
#include "FunDSPHChrono.h"

#include "chrono/fea/ChContactSurface.h"

#ifndef DISABLE_CHRONO_GPU
#define DISABLE_CHRONO_GPU
#endif

#include "chrono/physics/ChSystem.h"

//-------- Physics dependencies ---------
#include "chrono/physics/ChBodyEasy.h"
#include "chrono/physics/ChSystemNSC.h"
#include "chrono/physics/ChSystemSMC.h"
#include "chrono/physics/ChContactMaterialNSC.h"
#include "chrono/physics/ChContactMaterialSMC.h"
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
#include <cfloat>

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
  std::string chver=CHRONO_VERSION; //<CHRONO_VERSION (major.minor.patch) is defined in ChConfig.h
  //-Remove the last character if it is a dot
  if (chver.size()>0 && chver[chver.size()-1]=='.')chver.erase(chver.size()-1);
  return chver;
}

//==============================================================================
/// Constructor
//==============================================================================
DSPHChronoLib::DSPHChronoLib(const JChronoData &chdata)
  : DsphChVersion("v9.1.5"),DsphChDate("11-12-2026")
   ,DsphVersion("v6.0.34"),ChronoVersion(ChVersion()+".14")
   ,ClassName("DSPHChronoLib") {
	Reset();
  //-Set path to Chrono data directory.
  SetChronoDataPath(CHRONO_DATA_DIR);
  DG=false;
  ChData=chdata;
  GetChDefaultParams();
  OmpThreads=chdata.GetOmpThreads();
  //MaxIter=chdata.GetMaxIter();
  UseSmc=chdata.GetContactMethod()==JChronoData::SMC?true:false;
#ifndef DISABLE_CHRONO_FEA
  UseFea=chdata.GetUseFea();
#endif //!DISABLE_CHRONO_FEA
  UseOmp=(OmpThreads<=1?false:true); //If UseOmp=true && OmpThreads<=1 throws a segmentation fault
  //-Config JChronoData
  ChData.SetExecMode(UseOmp?"Parallel (OpenMP)":"Single Core");
  //-Set index solver
  if(ChData.GetSolverAuto()){
    JChronoData chauto=ChData;
    SolverIx=fdsch::GetSolverChIxAuto(UseFea,chauto);
    ChData.SetSolver(chauto.GetSolver());
    ChData.SetSolverAuto();
  }else SolverIx=fdsch::GetSolverChIx(UseFea,ChData.GetSolver());
  if(chdata.GetTimeStepper()==JChronoData::TpTStepperType::HHT && !UseFea)
    fun::Run_ExceptioonFun("Chrono timestepper HHT is only supported for FEA bodies.");
  TimeStepperIx=fdsch::GetTimeStepperIndex(chdata.GetTimeStepper());
#ifndef DISABLE_CHRONO_FEA
  if(UseFea)FeaBeamsObj=new FeaBeams();
#endif //!DISABLE_CHRONO_FEA
}

//==============================================================================
/// Destructor
//==============================================================================
DSPHChronoLib::~DSPHChronoLib(){
  delete FeaBeamsObj;
  FeaBeamsObj=NULL;
}

//==============================================================================
/// Initialisation of variables
//==============================================================================
void DSPHChronoLib::Reset(){
  FeaBeamsObj=NULL;
  UseFea=UseSmc=UseOmp=false;
  OmpThreads=1;
  CollisionCoef=0;
  LastChDt=0;
  LastChSubsteps=1;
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
  tx=tx + "\n <" + fun::StrUpper("DSPHCHRONOLIB") + "> Copyright (c) 2026 by ";
  tx=tx+"\n I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cpc.2022.108581).\n";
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

//=============================================================================
/// Completes the default parameters of Chrono if they are not defined in the XML.
//=============================================================================

void DSPHChronoLib::GetChDefaultParams(){
  JChronoData::StMatCoef smat=ChData.GetMatCoef();

  if(ChData.GetContactMethod()==JChronoData::SMC){
    ChContactMaterialSMC mat;
    if(smat.Kfric==FLT_MAX)       smat.Kfric=mat.GetSlidingFriction();
    if(smat.Sfric==FLT_MAX)       smat.Sfric=mat.GetStaticFriction();
    if(smat.Restitution==FLT_MAX) smat.Restitution=mat.GetRestitution();
  }
  else{
    ChContactMaterialNSC mat;
    if(smat.Kfric==FLT_MAX)       smat.Kfric=mat.GetSlidingFriction();
    if(smat.Sfric==FLT_MAX)       smat.Sfric=mat.GetStaticFriction();
    if(smat.Restitution==FLT_MAX) smat.Restitution=mat.GetRestitution();
  }

  ChContactMaterialSMC smcmat;
  if(smat.Young==FLT_MAX)   smat.Young=smcmat.GetYoungModulus();
  if(smat.Poisson==FLT_MAX) smat.Poisson=smcmat.GetPoissonRatio();
  ChData.SetMatCoef(smat);

  JChronoData::StNscParams nscp=ChData.GetNscParams();
  ChContactMaterialNSC nscmat;
  if(nscp.RollingFriction==FLT_MAX)    nscp.RollingFriction=nscmat.GetRollingFriction();
  if(nscp.SpinningFriction==FLT_MAX)   nscp.SpinningFriction=nscmat.GetSpinningFriction();
  if(nscp.DampingF==FLT_MAX)           nscp.DampingF=nscmat.GetDampingF();
  if(nscp.Compliance==FLT_MAX)         nscp.Compliance=nscmat.GetCompliance();
  if(nscp.ComplianceT==FLT_MAX)        nscp.ComplianceT=nscmat.GetComplianceT();
  if(nscp.ComplianceRolling==FLT_MAX)  nscp.ComplianceRolling=nscmat.GetComplianceRolling();
  if(nscp.ComplianceSpinning==FLT_MAX) nscp.ComplianceSpinning=nscmat.GetComplianceSpinning();
  ChData.SetNscParams(nscp);

  JChronoData::StSmcParams smcp=ChData.GetSmcParams();
  if(smcp.Kn==FLT_MAX)       smcp.Kn=smcmat.GetKn();
  if(smcp.Gn==FLT_MAX)       smcp.Gn=smcmat.GetGn();
  if(smcp.Adhesion==FLT_MAX) smcp.Adhesion=smcmat.GetAdhesion();
  ChData.SetSmcParams(smcp);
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
  const JChronoData::StMatCoef smat=ChData.GetMatCoef();
  if(UseSmc){ //SMooth Contacts
    auto material=std::make_shared<ChContactMaterialSMC>();
    const JChronoData::StSmcParams smcp=ChData.GetSmcParams();
    const float young=(body.GetYoung()!=FLT_MAX? body.GetYoung(): smat.Young);
    const float poisson=(body.GetPoisson()!=FLT_MAX? body.GetPoisson(): smat.Poisson);
    const float kfric=(body.GetKfric()!=FLT_MAX? body.GetKfric(): smat.Kfric);
    const float sfric=(body.GetSfric()!=FLT_MAX? body.GetSfric(): smat.Sfric);
    const float rest=(body.GetRestitu()!=FLT_MAX? body.GetRestitu(): smat.Restitution);
    if(young!=FLT_MAX)material->SetYoungModulus(young);
    if(poisson!=FLT_MAX)material->SetPoissonRatio(poisson);
    if(kfric!=FLT_MAX)material->SetSlidingFriction(kfric);
    if(sfric!=FLT_MAX)material->SetStaticFriction(sfric);
    if(rest!=FLT_MAX)material->SetRestitution(rest);
    material->SetImposeFric(body.GetImposeFric());
    if(smcp.Kn!=FLT_MAX)material->SetKn(smcp.Kn);
    if(smcp.Gn!=FLT_MAX)material->SetGn(smcp.Gn);
    if(smcp.Adhesion!=FLT_MAX)material->SetAdhesion(smcp.Adhesion);
    return material;
  }
  else {//Non Smooth Contacts
    auto material=std::make_shared<ChContactMaterialNSC>();
    const JChronoData::StNscParams nscp=ChData.GetNscParams();
    const float kfric=(body.GetKfric()!=FLT_MAX? body.GetKfric(): smat.Kfric);
    const float sfric=(body.GetSfric()!=FLT_MAX? body.GetSfric(): smat.Sfric);
    const float rest=(body.GetRestitu()!=FLT_MAX? body.GetRestitu(): smat.Restitution);
    if(kfric!=FLT_MAX)material->SetSlidingFriction(kfric);
    if(sfric!=FLT_MAX)material->SetStaticFriction(sfric);
    if(rest!=FLT_MAX)material->SetRestitution(rest);
    if(nscp.RollingFriction!=FLT_MAX)material->SetRollingFriction(nscp.RollingFriction);
    if(nscp.SpinningFriction!=FLT_MAX)material->SetSpinningFriction(nscp.SpinningFriction);
    if(nscp.DampingF!=FLT_MAX)material->SetDampingF(nscp.DampingF);
    if(nscp.Compliance!=FLT_MAX)material->SetCompliance(nscp.Compliance);
    if(nscp.ComplianceT!=FLT_MAX)material->SetComplianceT(nscp.ComplianceT);
    if(nscp.ComplianceRolling!=FLT_MAX)material->SetComplianceRolling(nscp.ComplianceRolling);
    if(nscp.ComplianceSpinning!=FLT_MAX)material->SetComplianceSpinning(nscp.ComplianceSpinning);
    material->SetImposeFric(body.GetImposeFric());
    return material;
  }
}

//<vs_chronofea_ini>
//==============================================================================
/// Configure the contact method using ChContactMaterialMesh of ChContactMaterialNodeCloud
//==============================================================================
void DSPHChronoLib::ConfigContactMethod(JChBodyFea::TpCollisionFea tp,std::shared_ptr<ChContactMaterial> mat
    ,std::shared_ptr<ChMesh> mesh,const std::vector<std::shared_ptr<ChNodeFEAxyzrot>>& nodes,double radius){
  //-The material and mesh of the beam.
  switch(tp){    
    case JChBodyFea::JChBodyFea::TpCollisionFea::Mesh_RigidBody:{ //-For collisions mesh-rigid bodies
      const double overlap=(!radius?CollisionCoef:radius);
      auto contactsurf=std::make_shared<ChContactSurfaceNodeCloud>(mat); 
      mesh->AddContactSurface(contactsurf);
      for(unsigned n=0;n<unsigned(nodes.size());n++)contactsurf->AddNode(nodes[n],overlap);
      if(nodes.empty())fun::Run_ExceptioonFun("Cannot activate FEA node-cloud collisions without FEA nodes.");
    }break;
    case JChBodyFea::TpCollisionFea::Mesh_Mesh:{  //-For collisions mesh-mesh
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
void DSPHChronoLib::ConfigureBodyFea(const JChBody* body,const double dp) {
	JChBodyFea *bodyFea=(JChBodyFea*)body;
  const std::string tx=fun::PrintStr("%s element is not allowed yet.",bodyFea->TypeFeaToStr().c_str());
  FeaBeamsObj->AddFeaBeam(bodyFea,Simulate2D,dp);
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
void DSPHChronoLib::ConfigForceActuator(const JChLinkLock *link,ChLinkLock* chlink){
  if(!link || !chlink)return;

  //-Linear forces.
  if(link->GetUseLinConst()){
    const double k=link->GetLinStiffness();
    const double c=link->GetLinDamping();
    ChLinkForce lforce;
    lforce.SetActive(true);
    lforce.SetSpringCoefficient(k);
    lforce.SetDampingCoefficient(c);
    chlink->SetForce_D(fdsch::MakeUniqueCopy<ChLinkForce>(lforce));
  }

  //-Torsional forces.
  if(link->GetUseRotConst()){
    const double k=link->GetStiffness();
    const double c=link->GetDamping();
    ChLinkForce rforce;
    rforce.SetActive(true);
    rforce.SetSpringCoefficient(k);
    rforce.SetDampingCoefficient(c);
    chlink->SetForce_R(fdsch::MakeUniqueCopy<ChLinkForce>(rforce));
  }
}
