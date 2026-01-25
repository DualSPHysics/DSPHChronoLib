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

/// \file DsChronoCpuSingle.cpp \brief Implements the class \ref DsChronoCpuSingle.

#include "DSPHChronoLib.h"
#include "Functions.h"
#include "FunDSPHChrono.h"

//-------- Physics dependencies ---------
#include "chrono/physics/ChBodyEasy.h"
#include "chrono/physics/ChSystemNSC.h"
#include "chrono/physics/ChSystemSMC.h"
#include "chrono/physics/ChContactMaterial.h"

//-------- FEA dependencies ---------
#include "chrono/fea/ChMesh.h"
#include "chrono/fea/ChLoadsBeam.h"
#include "chrono/fea/ChContactSurfaceNodeCloud.h"
#include "chrono/fea/ChLinkNodeRotFrame.h"
#include "chrono/fea/ChContactSurfaceMesh.h"
#include "chrono/physics/ChLoadContainer.h"

//-------- Solver dependencies ---------
#include "chrono/solver/ChSolverBB.h"
#include "chrono/solver/ChIterativeSolverLS.h"

//-------- Core dependencies ---------
#include "chrono/core/ChVector3.h"

#include <cmath>
#include <string>
#include <fstream>
#include <omp.h>
#include <memory.h>

#include "FeaBeams.h"

//-Use the namespace of Chrono.
using namespace ::chrono;
using namespace ::chrono::fea;

//-------------------------------------------------------------------------------------
/// ----------------------------DsChronoCpuSingle--------------------------------------
//-------------------------------------------------------------------------------------

//==============================================================================
/// Constructor.
//==============================================================================
DsChronoCpuSingle::DsChronoCpuSingle(const JChronoData &chdata)
  : DSPHChronoLib(chdata){

  //-Create a Chrono physical system.
  if(UseSMC) MphysicalSystem=new ChSystemSMC;
  else       MphysicalSystem=new ChSystemNSC;

  auto csys_type=ChCollisionSystem::Type::BULLET;
  MphysicalSystem->SetCollisionSystemType(csys_type); //-Set the collision system type, default is Bullet, but can be changed to Chrono::collision::ChCollisionSystemBullet or Chrono::collision::ChCollisionSystemChrono.

  MphysicalSystem->SetGravitationalAcceleration(ChVector3d(0.0,0.0,0.0)); //-Gravity force already coming from DPSH
  MphysicalSystem->SetNumThreads(OmpThreads);

  if     (SolverIx==fdsch::EnumToInt(ChSolver::Type::BARZILAIBORWEIN)) MphysicalSystem->SetSolver(std::make_shared<ChSolverBB>());
  else if(SolverIx==fdsch::EnumToInt(ChSolver::Type::MINRES))          MphysicalSystem->SetSolver(std::make_shared<ChSolverMINRES>()); 
  
  //-Set time stepper type
  if     (TimeStepperIx==fdsch::EnumToInt(ChTimestepper::Type::EULER_IMPLICIT_LINEARIZED)) MphysicalSystem->SetTimestepperType(ChTimestepper::Type::EULER_IMPLICIT_LINEARIZED);
  else if(TimeStepperIx==fdsch::EnumToInt(ChTimestepper::Type::HHT))                       MphysicalSystem->SetTimestepperType(ChTimestepper::Type::HHT); 

  MphysicalSystem->SetMaxPenetrationRecoverySpeed(0.1);
  //MphysicalSystem->SetMinBounceSpeed(0.05);

  //- Configures Collision model
  //Setting the value of the envelope/margin (These settings will affect collision shapes that are created after these function calls.)
  ChCollisionModel::SetDefaultSuggestedEnvelope(ChData.GetDp());
  ChCollisionModel::SetDefaultSuggestedMargin(ChData.GetDp());
  if(UseSMC){
    //-Set default effective radius of curvature for all SMC contacts.  
    ChCollisionInfo::SetDefaultEffectiveCurvatureRadius(1); //Default=0.1 
    //ChCollisionModel::SetDefaultSuggestedEnvelope(0);
  }
  //<vs_chronofea_ini>
  if(UseFEA){
    auto msolver=std::static_pointer_cast<ChSolverMINRES>(MphysicalSystem->GetSolver());
    //msolver->SetVerbose(true);
    //msolver->SetDiagonalPreconditioning(true);
  }
  //<vs_chronofea_end>
}

//==============================================================================
/// Destructor.
//==============================================================================
DsChronoCpuSingle::~DsChronoCpuSingle(){
  if(MphysicalSystem)MphysicalSystem=NULL;
}

//==============================================================================
/// Loads data for bodies and configures objects.
//==============================================================================
void DsChronoCpuSingle::Config(std::string dirout,bool svdata,bool simulate2d){
  //PrintLicense();

  DirOut=dirout;
  Simulate2D=simulate2d;
  CollisionCoef=ChData.GetDp()*ChData.GetCollisionDp();
  
  //<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
  //-Add mesh to the system
  if(UseFEA){
    auto mesh=FeaBeamsObj->GetGbMesh();
    //-Initialize the mesh
    mesh->SetAutomaticGravity(ChData.GetUseGravity());
    if(ChData.GetUseGravity()) mesh->SetGravity(fdsch::Real3ToChVec(ChData.GetGravity()));
    MphysicalSystem->AddMesh(mesh);   //-Add the mesh to the system
    if(!MphysicalSystem->SearchMesh(FeaBeamsObj->ClassName.c_str()))fun::Run_ExceptioonFun(fun::PrintStr("The mesh of the FEA bodies is missing."));
  }

  //-Loop for chrono fea nodes
  if(UseFEA && ChData.GetNodeCount()) FeaBeamsObj->ConfigNodes(ChData);
#endif
  //<vs_chronofea_end>

  //-Loop for chrono bodies
  for(unsigned cb=0; cb<ChData.GetBodyCount(); cb++){
    const JChBody* body=ChData.GetBody(cb);
    if(body->Type==JChBody::BD_Floating)     ConfigFloating(body);
    else if(body->Type==JChBody::BD_Fixed)   ConfigFixed(body);
    else if(body->Type==JChBody::BD_Moving)  ConfigMoving(body);
    else fun::Run_ExceptioonFun("Type of body is invalid.");
  } //all bodies are created in chrono

  //-Loop for chrono links
  for(unsigned ck=0; ck<ChData.GetLinkCount(); ck++){
    const JChLink* link=ChData.GetLink(ck);
    if(link->Type!=JChLink::LK_Free            && link->Type!=JChLink::LK_Hinge        
      &&link->Type!=JChLink::LK_Pulley         && link->Type!=JChLink::LK_Spheric     
      &&link->Type!=JChLink::LK_PointLine      && link->Type!=JChLink::LK_LinearSpring
      &&link->Type!=JChLink::LK_CoulombDamping && link->Type!=JChLink::LK_PointFrame)fun::Run_ExceptioonFun("Type of link is invalid.");
    unsigned nb=link->GetBodyRefCount();
    if(DG)printf("++> number of bodies is [%u] \n",nb);
    if(nb==0)fun::Run_ExceptioonFun("At least one body per link is necessary.");
    const JChBody* body0=link->GetBodyRef(0);
    const JChBody* body1=(nb>1?link->GetBodyRef(1):NULL);

    auto fb0=MphysicalSystem->SearchBody(body0->IdName.c_str());
    auto fb1=(nb>1?MphysicalSystem->SearchBody(body1->IdName.c_str()):std::make_shared<ChBody>()); // - if it exists recover the body from the chrono system, if not create a new one to populate after
    if(nb<2){ //-Create a virtual hinge body, this is attached to a point in space
      //ChVector3d COG_hinge(0, 0, 0); //surprisingly ok...
      //fb1->SetPos(COG_hinge);
      fb1->SetFixed(true);
      fb1->SetName("virtual_body");
      fb1->AddAccumulator();
      MphysicalSystem->Add(fb1);
      fb1->EnableCollision(false);
    }
    if(DG)printf("++> body.name0:[%s] \n",fb0->GetName().c_str());
    if(DG)printf("++> body.name1:[%s] \n",fb1->GetName().c_str());

    //-Create the desired link
    if(link->Type==JChLink::LK_Free){
      const JChLinkFree* linktype=(const JChLinkFree*)link;
      if(DG)printf("++> hinge was well selected \n");
      auto MyLink=std::make_shared<ChLinkLockFree>();
      const tdouble3 sldvector=fdsch::VecUnitary(linktype->GetSlidingVector());
      tdouble3 rotpoint=linktype->GetRotPoint();
      if(DG)printf("++> rotpoint:[%f %f %f] \n",rotpoint.x,rotpoint.y,rotpoint.z);
      //const tdouble3 rotvector=VecUnitary(linktype->GetRotVector());
      if(DG)printf("++> sldvector:[%f %f %f] \n",sldvector.x,sldvector.y,sldvector.z);
      //if(DG)printf("++> rotvector:[%f %f %f] \n",rotvector.x,rotvector.y,rotvector.z);
      ChVector3d rev_point(rotpoint.x,rotpoint.y,rotpoint.z); // rotation point				
      MyLink->Initialize(fb0,fb1,ChFrame<>(rev_point)); 
      MyLink->SetName(linktype->Name);
      if(DG)printf("++> link was initialized ok \n");
      ChLinkForce *lforce=new ChLinkForce;//-Linear force
      ChLinkForce *rforce=new ChLinkForce;//-Rotational force
      ConfigForceActuator(linktype,lforce,rforce);
      if(lforce)MyLink->SetForce_D(std::make_unique<ChLinkForce>(*lforce)); //-Add a translational spring damper to the lock point joint			
      if(rforce)MyLink->SetForce_R(std::make_unique<ChLinkForce>(*rforce)); //-Add a rotational spring damper to the lock point joint		
      MphysicalSystem->AddLink(MyLink);
    }
    if(link->Type==JChLink::LK_Hinge){
      const JChLinkHinge* linktype=(const JChLinkHinge*)link;
      if(DG)printf("++> hinge was well selected \n");
      auto MyLink=std::make_shared<ChLinkLockRevolute>();
      const tdouble3 rotpoint=linktype->GetRotPoint();
      const tdouble3 rotvector=fdsch::VecUnitary(linktype->GetRotVector());
      ChVector3d rev_point(rotpoint.x,rotpoint.y,rotpoint.z); // rotation point
      //now we need to build a quaternion that rotates the default z axis to our desired axis
      const double ang=acos(rotvector.z);// *180. / 3.14159265; //angle shortcut, since the default is always (0,0,1)
      tdouble3 to_q;
      to_q.x=rotvector.y; to_q.y=-rotvector.x; to_q.z=0; //external product shortcut, this is the normal vector to the default z from chrono and our desired rotation vector
      ChVector3d rotvec(to_q.x,to_q.y,to_q.z); // rotation vector
      rotvec.Normalize();
      if(DG)printf("++> link parameters are ok \n");
      MyLink->Initialize(fb0,fb1,ChFrame<>(rev_point,QuatFromAngleAxis(ang,rotvec)));
      MyLink->SetName(linktype->Name);
      if(DG)printf("++> link was initialized ok \n");
      ChLinkForce *lforce=new ChLinkForce;//-Linear force
      ChLinkForce *rforce=new ChLinkForce;//-Rotational force
      ConfigForceActuator(linktype,lforce,rforce);
      if(lforce)MyLink->SetForce_D(std::make_unique<ChLinkForce>(*lforce)); //-Add a translational spring damper to the lock point joint			
      if(rforce)MyLink->SetForce_R(std::make_unique<ChLinkForce>(*rforce)); //-Add a rotational spring damper to the lock point joint		
      MphysicalSystem->AddLink(MyLink);
    }
    if(link->Type==JChLink::LK_Spheric){
      const JChLinkSpheric* linktype=(const JChLinkSpheric*)link;
      auto MyLink=std::make_shared<ChLinkLockSpherical>();
      const tdouble3 rotpoint=linktype->GetRotPoint();
      ChVector3d rev_point(rotpoint.x,rotpoint.y,rotpoint.z); // rotation point
      MyLink->Initialize(fb0,fb1,ChFrame<>(rev_point));
      MyLink->SetName(linktype->Name);
      ChLinkForce *lforce=new ChLinkForce;//-Linear force
      ChLinkForce *rforce=new ChLinkForce;//-Rotational force
      ConfigForceActuator(linktype,lforce,rforce);
      if(lforce)MyLink->SetForce_D(std::make_unique<ChLinkForce>(*lforce)); //-Add a translational spring damper to the lock point joint			
      if(rforce)MyLink->SetForce_R(std::make_unique<ChLinkForce>(*rforce)); //-Add a rotational spring damper to the lock point joint		
      MphysicalSystem->AddLink(MyLink);
    }
    if(link->Type==JChLink::LK_PointLine){
      const JChLinkPointLine* linktype=(const JChLinkPointLine*)link;
      const int nlk=(linktype->GetRotVector()==TDouble3(0)?1:(linktype->GetRotVector2()==TDouble3(0)?2:3));
      for(int clk=0; clk<nlk; clk++){
        auto MyLink=std::make_shared<ChLinkLockPointLine>(); //-this stupid thing has the xx axis as default, because of reasons. 
        const tdouble3 sldvector=fdsch::VecUnitary(linktype->GetSlidingVector());
        tdouble3 rotpoint=linktype->GetRotPoint();
        if(clk==1)rotpoint=rotpoint+linktype->GetRotVector();
        if(clk==2)rotpoint=rotpoint+linktype->GetRotVector2();
        if(DG)printf("++> rotpoint[%d]:[%f %f %f] \n",clk,rotpoint.x,rotpoint.y,rotpoint.z);
        //const tdouble3 rotvector=VecUnitary(linktype->GetRotVector());
        if(DG)printf("++> sldvector:[%f %f %f] \n",sldvector.x,sldvector.y,sldvector.z);
        //if(DG)printf("++> rotvector:[%f %f %f] \n",rotvector.x,rotvector.y,rotvector.z);
        ChVector3d rev_point(rotpoint.x,rotpoint.y,rotpoint.z); // rotation point				
        //now we need to build a quaternion that rotates the default z axis to our desired axis
        //const double ang=acos(rotvector.z);
        const double ang=acos(sldvector.x);
        tdouble3 to_q;
        //to_q.x=rotvector.y; to_q.y=-rotvector.x; to_q.z=0; //external product shortcut
        to_q.x=0; to_q.y=-sldvector.z; to_q.z=-sldvector.y; //external product shortcut
        ChVector3d rotvec(to_q.x,to_q.y,to_q.z); // rotation vector
        rotvec.Normalize();
        if(DG)printf("++> sldvector:[%f %f %f], ang:[%f] \n",to_q.x,to_q.y,to_q.z,ang);
        MyLink->Initialize(fb0,fb1,ChFrame<>(rev_point,QuatFromAngleAxis(ang,rotvec)));
        std::string linkname=linktype->Name;
        if(clk==1)linkname=linkname+"_AUTO";
        if(clk==2)linkname=linkname+"_AUTO2";
        MyLink->SetName(linkname);
        ChLinkForce *lforce=new ChLinkForce;//-Linear force
        ChLinkForce *rforce=new ChLinkForce;//-Rotational force
        ConfigForceActuator(linktype,lforce,rforce);
        if(lforce)MyLink->SetForce_D(std::make_unique<ChLinkForce>(*lforce)); //-Add a translational spring damper to the lock point joint			
        if(rforce)MyLink->SetForce_R(std::make_unique<ChLinkForce>(*rforce)); //-Add a rotational spring damper to the lock point joint		
        MphysicalSystem->AddLink(MyLink);
      }
    }
    if(link->Type==JChLink::LK_Pulley){
      const JChLinkPulley* linktype=(const JChLinkPulley*)link;
      if(DG)printf("++> hinge was well selected \n");
      auto MyLink=std::make_shared<ChLinkLockPulley>();
      const tdouble3 rotpoint=linktype->GetRotPoint();
      const tdouble3 rotvector=fdsch::VecUnitary(linktype->GetRotVector());
      ChVector3d rev_point(rotpoint.x,rotpoint.y,rotpoint.z); // rotation point
      //now we need to build a quaternion that rotates the default z axis to our desired axis
      const double ang=acos(rotvector.z);// *180. / 3.14159265; //angle shortcut, since the default is always (0,0,1)
      tdouble3 to_q;
      to_q.x=rotvector.y; to_q.y=-rotvector.x; to_q.z=0; //external product shortcut, this is the normal vector to the default z from chrono and our desired rotation vector
      ChVector3d rotvec(to_q.x,to_q.y,to_q.z); // rotation vector
      rotvec.Normalize();
      if(DG)printf("++> link parameters are ok \n");
      //-Create a virtual fixed body to allow only the rotation motions
      auto fixed=std::make_shared<ChBody>();
      fixed->SetFixed(true);
      fixed->SetName("virtual_body_pulley");
      MphysicalSystem->Add(fixed);
      fixed->EnableCollision(false);
      //-Apply rotation to slave object
      //fb1->SetRot(QuatFromAngleAxis(ang, rotvec));
      //-Create revolute for slave body
      auto link_rev=std::make_shared<ChLinkLockRevolute>();
      link_rev->Initialize(fb1,fixed,ChFrame<>(rev_point,QuatFromAngleAxis(ang,rotvec)));
      MphysicalSystem->AddLink(link_rev);
      //-Initialize the pulley between two objects
      MyLink->Initialize(fb0,fb1,ChFrame<>(VNULL,QuatFromAngleAxis(ang,rotvec)));
      MyLink->SetFrameShaft1(ChFrame<>(VNULL,QuatFromAngleAxis(ang,rotvec)));
      MyLink->SetFrameShaft2(ChFrame<>(VNULL,QuatFromAngleAxis(ang,rotvec)));
      MyLink->SetRadius1(linktype->GetRadius());
      MyLink->SetRadius2(linktype->GetRadius2());
      //MyLink->Set_checkphase(true); // synchro belts don't tolerate slipping: this avoids it as numerical errors accumulate.
      MyLink->SetName(linktype->Name);
      if(DG)printf("++> link was initialized ok \n");
      MphysicalSystem->AddLink(MyLink);
    }
    if(link->Type==JChLink::LK_LinearSpring){
      const JChLinkLinearSpring* linktype=(const JChLinkLinearSpring*)link;
      //MySpringForce force;
      auto MyLink=std::make_shared<ChLinkTSDA>(); //-this one needes 2 points.
      const tdouble3 pointfb0=linktype->GetPointfb0();
      const tdouble3 pointfb1=linktype->GetPointfb1();
      ChVector3d point0(pointfb0.x,pointfb0.y,pointfb0.z); // point in fb0
      ChVector3d point1(pointfb1.x,pointfb1.y,pointfb1.z); // point in fb1			
      MyLink->Initialize(fb0,fb1,false,point0,point1);
      MyLink->SetRestLength(linktype->GetRestLength());
      MyLink->SetName(linktype->Name);
      MyLink->SetSpringCoefficient(linktype->GetStiffness());
      MyLink->SetDampingCoefficient(linktype->GetDamping());
      //MyLink->Set_SpringCallback(&force);
      MphysicalSystem->AddLink(MyLink);
    }
    if(link->Type==JChLink::LK_CoulombDamping){
      const JChLinkCoulombDamping* linktype=(const JChLinkCoulombDamping*)link;
      //MySpringForce force;
      auto MyLink=std::make_shared<ChLinkCoulombDamping>(); //-this one needes 2 points.
      const tdouble3 pointfb0=linktype->GetPointfb0();
      const tdouble3 pointfb1=linktype->GetPointfb1();
      ChVector3d point0(pointfb0.x,pointfb0.y,pointfb0.z); // point in fb0
      ChVector3d point1(pointfb1.x,pointfb1.y,pointfb1.z); // point in fb1			
      MyLink->Initialize(fb0,fb1,false,point0,point1,linktype->GetCoulombDamping());
      MyLink->SetRestLength(linktype->GetRestLength());
      MyLink->SetName(linktype->Name);
      MyLink->SetSpringCoefficient(0); //Not used for CoulombDamping
      MyLink->SetDampingCoefficient(0); //Not used for CoulombDamping
      //MyLink->Set_SpringCallback(&force);
      MphysicalSystem->AddLink(MyLink);
    }
    //<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
    if(link->Type==JChLink::LK_PointFrame){
      const JChLinkPointFrame* linktype=(const JChLinkPointFrame*)link;
      //-Get link bodies
      const JChBody    *b=ChData.GetBody(linktype->IdBody1);
      const JChNodeFea *node=ChData.GetNodeFeaByRef(linktype->NodeRef);
      //-Check that one of them is a FEA element
      if(b->GetUseFEA() )fun::Run_ExceptioonFun("IdBody of LK_PointFrame should be a rigid body.");
      //-Get Chrono objects
      auto chbody=MphysicalSystem->SearchBody(b->IdName.c_str());
      if(!node || !chbody) fun::Run_ExceptioonFun("The elements of LK_PointFrame are missing.");
      //-Get nodes from mesh
      auto mesh=FeaBeamsObj->GetGbMesh();
      //if(!MphysicalSystem->SearchMesh(b1->IdName.c_str()) || !mesh)fun::Run_ExceptioonFun(fun::PrintStr("The mesh of BodyFEA \"%s\" is missing.",b1->IdName.c_str()));
      if(!MphysicalSystem->SearchMesh(FeaBeamsObj->ClassName.c_str()) || !mesh)fun::Run_ExceptioonFun(fun::PrintStr("The mesh of BodyFEA \"%s\" is missing.",b->IdName.c_str()));
      auto chnode=fdsch::GetFeaNodeByRef(node->GetRef(),mesh->GetNodes());
      if(!chnode)fun::Run_ExceptioonFun(fun::PrintStr("FeaNode ref=%d does not exist.",node->GetRef()));  
      //-Get rot point
      const tdouble3 rotpoint=linktype->GetRotPoint();
      //-Configure elements to attach
      if(auto mnode=std::dynamic_pointer_cast<ChNodeFEAxyzrot>(chnode)){
        auto MyLink=std::make_shared<ChLinkNodeRotFrame>(); //-this one needs a FEA node and a body.
        //-Configure point where the elements will be attached
        if(rotpoint==TDouble3(DBL_MAX)) MyLink->Initialize(mnode,chbody);
        else  {
          ChVector3d chpoint(rotpoint.x,rotpoint.y,rotpoint.z);
          MyLink->Initialize(mnode,chbody,&chpoint);
        }
        MyLink->SetName(linktype->Name);
        MphysicalSystem->Add(MyLink);
      }
      else fun::Run_ExceptioonFun(fun::PrintStr("Could not obtain the Node %d of FEA element %s.",node->GetRef(),b->IdName.c_str()));
    }
#endif
//<vs_chronofea_end>

  } //all links are created in chrono
 
  //-Saves header for forces for each body and link (ChronoLink_forces.csv, ChronoBody_forces.csv).
  if(svdata)SaveForcesHead();
  RunState=RSTATE_Init;
}

//==============================================================================
/// Configures floating bodies
//==============================================================================
void DsChronoCpuSingle::ConfigFloating(const JChBody* body){
  if(!body->GetUseFEA()){ //-Not Use FEA objects
    const double mass=body->GetMass();
    const tdouble3 center=body->GetCenter(); //not used as it is read from a .obj mesh
    ChVector3d COG(center.x,center.y,center.z);
    const tmatrix3f inertiaf=ToTMatrix3f(body->GetInertia()); //also computed from the mesh, but we want it to be coherent with DSPH inertia computation
    std::string objname=ChData.GetDataDir()+body->GetModelFile();
    //printf("Mo---------> [%s]\n",objname.c_str());
    if(!body->GetModelFile().empty()&&!fun::FileExists(objname))fun::Run_ExceptioonFileFun("Model file for floating body is missing.",objname);
    std::shared_ptr<ChContactMaterial> material=nullptr;
    //Need to attribute collision parameters				
    //Might be important to define object families to disregard contacts between mechanism parts for example
    if(ChData.GetUseCollision()) {
      material=ConfigSurfaceBody(*body);
      if(!material)fun::Run_ExceptioonFun(fun::PrintStr("Cannot activate collisions when the material is undefined (mkbound=%u).",body->MkBound));
    }
    const bool collide=ChData.GetUseCollision()&&!body->GetModelFile().empty();
    auto RigBody=std::make_shared<ChBodyEasyMesh>(objname.c_str(),1000,false,false,collide,material,CollisionCoef);
    //if mesh is not read, it still creates a body object
    MphysicalSystem->Add(RigBody);  //Added to chrono scene
    ChMatrix33<> global_csys(1); //-global coord system
    RigBody->SetFrameCOMToRef(ChFrame<>(COG,global_csys)); //setting the COG according to DSPH, not by mesh baricenter
    RigBody->SetMass(mass);
    RigBody->SetInertiaXX(ChVector3d(inertiaf.a11,inertiaf.a22,inertiaf.a33));
    RigBody->SetInertiaXY(ChVector3d(inertiaf.a12,inertiaf.a23,inertiaf.a13));
    RigBody->SetName(body->IdName);
    RigBody->SetFixed(false);
    RigBody->AddAccumulator();
    //-Apply the initial imposed velocity.
    ApplyInitialVel(*body,RigBody.get());
  }
  //<vs_chronofea_ini>
  #ifndef DISABLE_CHRONO_FEA
  else if(UseFEA && body->GetUseFEA())ConfigFea(body);
  #endif
  //<vs_chronofea_end>
}

//<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
//==============================================================================
/// Configures Finite Element Analysis bodies
//==============================================================================
void DsChronoCpuSingle::ConfigFea(const JChBody* body){
  //-For FEA objects
  ConfigureBodyFEA(body,ChData.GetDp());
  //-Configures the feabeam
  FeaBeam *feabeam=FeaBeamsObj->GetFeaBeam(body->IdName); //-Gets the feabeam by IdName
  const JChBodyFEA bodyfea=*(JChBodyFEA*)body;
  std::shared_ptr<ChContactMaterial> material=nullptr;
  //Need to attribute collision parameters
  if(ChData.GetUseCollision()){
    material=ConfigSurfaceBody(*body);
    if(!material)fun::Run_ExceptioonFun(fun::PrintStr("Cannot activate collisions when the material is undefined (mkbound=%u).",body->MkBound));
    ConfigContactMethod(bodyfea.GetCollisionMode(),material,FeaBeamsObj->GetGbMesh(),feabeam->GetPointR());
  }

  //-For Linear loads
  if(feabeam && feabeam->GetUseLinLoads())MphysicalSystem->Add(feabeam->GetLoadContainer()); //Stores the container for linear loads
}
#endif
//<vs_chronofea_end>

//==============================================================================
/// Configures fixed bodies
//==============================================================================
void DsChronoCpuSingle::ConfigFixed(const JChBody *body){
  //Getting fixed boundaries
  std::string objname=ChData.GetDataDir()+body->GetModelFile();
  if(!body->GetModelFile().empty()&&!fun::FileExists(objname))fun::Run_ExceptioonFileFun("Model file for fixed body is missing.",objname);
  std::shared_ptr<ChContactMaterial> material=nullptr;
  //Need to attribute collision parameters				
  //Might be important to define object families to disregard contacts between mechanism parts for example
  if(ChData.GetUseCollision()) {
    material=ConfigSurfaceBody(*body);
    if(!material)fun::Run_ExceptioonFun(fun::PrintStr("Cannot activate collisions when the material is undefined (mkbound=%u).",body->MkBound));
  }
  const bool collide=ChData.GetUseCollision()&&!body->GetModelFile().empty();
  auto RigBound=std::make_shared< ChBodyEasyMesh >(objname.c_str(),1000,false,false,collide,material,CollisionCoef);
  //if mesh is not read, it still creates a body object
  MphysicalSystem->Add(RigBound);  //Added to chrono scene
  RigBound->SetName(body->IdName);
  RigBound->SetFixed(true);
  RigBound->AddAccumulator();
}

//==============================================================================
/// Configures moving bodies
//==============================================================================
void DsChronoCpuSingle::ConfigMoving(const JChBody *body){
  //Getting moving boundaries
  const double mass=body->GetMass();
  const tdouble3 center=body->GetCenter(); //not used as it is read from a .obj mesh
  ChVector3d COG(center.x,center.y,center.z);
  std::string objname=ChData.GetDataDir()+body->GetModelFile();
  if(!body->GetModelFile().empty()&&!fun::FileExists(objname))fun::Run_ExceptioonFileFun("Model file for moving body is missing.",objname);
  std::shared_ptr<ChContactMaterial> material=nullptr;
  //Need to attribute collision parameters				
  //Might be important to define object families to disregard contacts between mechanism parts for example
  if(ChData.GetUseCollision()) {
    material=ConfigSurfaceBody(*body);
    if(!material)fun::Run_ExceptioonFun(fun::PrintStr("Cannot activate collisions when the material is undefined (mkbound=%u).",body->MkBound));
  }
  const bool collide=ChData.GetUseCollision()&&!body->GetModelFile().empty();
  auto MovBound=std::make_shared< ChBodyEasyMesh >(objname.c_str(),1000,false,false,collide,material,CollisionCoef);;
  //if mesh is not read, it still creates a body object
  MphysicalSystem->Add(MovBound);  //Added to chrono scene
  ChMatrix33<> global_csys(1); //-global coord system
  MovBound->SetFrameCOMToRef(ChFrame<>(COG,global_csys)); //-seting the COG according to DSPH, not by mesh baricenter
  MovBound->SetName(body->IdName);
  MovBound->SetFixed(false);
  MovBound->SetMass(mass);
  MovBound->AddAccumulator();
}

//==============================================================================
/// Loads inertia for bodies.
//==============================================================================
void DsChronoCpuSingle::Config_Inertia(){
  for(unsigned cb=0; cb<ChData.GetBodyCount(); cb++){
    const JChBody* body=ChData.GetBody(cb);
    if(body->Type==JChBody::BD_Floating && !body->GetUseFEA()) { 
      const tmatrix3f inertiaf=ToTMatrix3f(body->GetInertia());
      auto fb=MphysicalSystem->SearchBody(body->IdName.c_str());
      fb->SetInertiaXX(ChVector3d(inertiaf.a11,inertiaf.a22,inertiaf.a33));
      fb->SetInertiaXY(ChVector3d(inertiaf.a12,inertiaf.a23,inertiaf.a13));
    }
  } //all bodies are created in chrono
}

//==============================================================================
/// Compute a given timestep for the full chrono physical system
//==============================================================================
bool DsChronoCpuSingle::RunChrono(double timestep,double dt,bool predictor){
  bool err=false;

  //-Update the system from the beginning until FtPause when it is used
  if(ChData.GetFtPause()>MphysicalSystem->GetChTime())MphysicalSystem->SetChTime(ChData.GetFtPause());

  //-Manages moving objects.
  for(unsigned cb=0;cb<ChData.GetBodyCount()&&!err;cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Moving && !ChData.GetBody(cb)->GetUseFEA()){
    JChBodyMoving *body=(JChBodyMoving*)ChData.GetBody(cb);
    auto mb=MphysicalSystem->SearchBody(body->IdName.c_str());
    if(mb!=NULL){
      tdouble3 vlin=TDouble3(0);
      tdouble3 vang=TDouble3(0);
      //-Load input data.
      if(body->GetMotionType()==JChBodyMoving::MV_Simple){
        //-Transforming the translation into linear velocities
        vlin=body->GetMotionSimple()/body->GetMotionDt();
        if(body->IdName=="ball_dbg")DG=true;
        if(DG)printf("DsChronoCpuSingle::RunChrono--> timestep:%f  dt:%f  MotionDt:%f  %s.vlin:(%f,%f,%f)\n",timestep,dt,body->GetMotionDt(),body->IdName.c_str(),vlin.x,vlin.y,vlin.z);
      }
      else if(body->GetMotionType()==JChBodyMoving::MV_Matrix){
        const tmatrix4d mvMatrix=body->GetMotionMatrix();
        //-Now we extract the translation and rotation from the matrix and transform into velocities
        vlin=TDouble3(mvMatrix.a14,mvMatrix.a24,mvMatrix.a34)/body->GetMotionDt(); //-Linear velocity.
        vang=TDouble3(mvMatrix.a11,mvMatrix.a22,mvMatrix.a33)/body->GetMotionDt(); //-Angular velocity.
      }
      else if(body->GetMotionType()!=JChBodyMoving::MV_None)fun::Run_ExceptioonFun(fun::PrintStr("Type of predefined motion applied to object \'%s\' is unknown.",body->IdName.c_str()));
      //-Applying the velocities to the body
      mb->SetPosDt(ChVector3d(vlin.x,vlin.y,vlin.z));
      mb->SetAngVelLocal(ChVector3d(vang.x,vang.y,vang.z));
    }
    else fun::Run_ExceptioonFun(fun::PrintStr("The moving object \'%s\' is missing.",body->IdName.c_str()));
  }


  //-Manages floating objects.
  double yref=0.0;
  for(unsigned cb=0;cb<ChData.GetBodyCount()&&!err; cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Floating && !ChData.GetBody(cb)->GetUseFEA()){
    JChBodyFloating *body=(JChBodyFloating*)ChData.GetBody(cb);
    auto fb=MphysicalSystem->SearchBody(body->IdName.c_str());
    //-Do time step and position, velocity e angular velocity of the floating object  
    if(fb!=NULL && body->GetInputData()){
      //-Apply imposed velocity.
      ApplyImposedVel(*body,fb.get());
      //-Apply motion constraints.
      if(!body->GetMotionFree()){
        const tint3 mov=body->GetTranslationFree();
        const ChVector3d vlin=fb->GetPosDt();
        fb->SetPosDt(ChVector3d((!mov.x?0:vlin.x()),(!mov.y?0:vlin.y()),(!mov.z?0:vlin.z())));
        const tint3 rot=body->GetRotationFree();
        const ChVector3d vang=fb->GetAngVelLocal();
        fb->SetAngVelLocal(ChVector3d((!rot.x?0:vang.x()),(!rot.y?0:vang.y()),(!rot.z?0:vang.z())));
      }
      //-Apply forces.
      {
        //-Load input data.
        const tfloat3 face=body->GetInputFace();
        const tfloat3 fomegaace=body->GetInputFomegaAce();
        //-Reset forces
        fb->EmptyAccumulator(0);
        //-Computing force
        ChVector3d force=fb->GetMass()*ChVector3d(face.x,face.y,face.z);
        //-Multiplies the force for the coefficient introduced by user.
        const tfloat3 fcoef=body->GetScaleForce();
        if(fcoef!=TFloat3(FLT_MAX))force=ChVector3d(force.x()*fcoef.x,force.y()*fcoef.y,force.z()*fcoef.z);
        //-Accumulate force
        fb->AccumulateForce(0,force,fb->GetPos(),false);
        //-Computing torque			
        ChVector3d torque=ChVector3d(fomegaace.x*fb->GetInertiaXX().x()+fb->GetInertiaXY().x()*fomegaace.y+fb->GetInertiaXY().z()*fomegaace.z,
          fomegaace.y*fb->GetInertiaXX().y()+fb->GetInertiaXY().x()*fomegaace.x+fb->GetInertiaXY().y()*fomegaace.z,
          fomegaace.z*fb->GetInertiaXX().z()+fb->GetInertiaXY().z()*fomegaace.x+fb->GetInertiaXY().y()*fomegaace.y);
        fb->AccumulateTorque(0,torque,false);
        yref=fb->GetPos().y();
      }
    }
    else fun::Run_ExceptioonFun(fun::PrintStr("The floating object \'%s\' is missing.",body->IdName.c_str()));
  }
  //<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
  else if(ChData.GetBody(cb)->Type==JChBody::BD_Floating && UseFEA && ChData.GetBody(cb)->GetUseFEA()){ //-For Finite Elements Analysis
    auto feabeam=FeaBeamsObj->GetFeaBeam(ChData.GetBody(cb)->IdName);
    feabeam->TransferForces(ChData.GetBody(cb)->GetScaleForce());
  }
#endif
  //<vs_chronofea_end>
  //-Establishes the variable coefficients to the link objects.
  if(ChData.GetUseVarLinkCoeff())SetVarLinkCoeff();

  //-PERFORM SIMULATION UP TO chronoTime  
  MphysicalSystem->DoFrameDynamics(timestep,dt);

  //-Clear motion data of moving bodies (it is important when body stop).
  if(!predictor){
    for(unsigned cb=0;cb<ChData.GetBodyCount()&&!err;cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Moving)((JChBodyMoving*)ChData.GetBody(cb))->ResetMotion();
  }
  //<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA 
  //-Writing data back to the FEA bodies in DSPH
  if(UseFEA)for(unsigned cb=0;cb<ChData.GetBodyCount() && !err;cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Floating && UseFEA && ChData.GetBody(cb)->GetUseFEA()){ //-For Finite Elements Analysis
    auto feabeam=FeaBeamsObj->GetFeaBeam(ChData.GetBody(cb)->IdName);
    feabeam->TransferData(dt);
  }
#endif
  //<vs_chronofea_end>

  //-Writing data back to the floating bodies in DSPH
  for(unsigned cb=0;cb<ChData.GetBodyCount()&&!err;cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Floating && !ChData.GetBody(cb)->GetUseFEA()){
    JChBodyFloating *body=(JChBodyFloating*)ChData.GetBody(cb);
    auto fb=MphysicalSystem->SearchBody(body->IdName.c_str());
    if(Simulate2D){
      ChVector3d Pos=ChVector3d(fb->GetPos().x(),yref,fb->GetPos().z());
      ChVector3d Vel=ChVector3d(fb->GetPosDt().x(),0.0,fb->GetPosDt().z());
      ChVector3d Omega=ChVector3d(0.0,fb->GetAngVelParent().y(),0.0);
      fb->SetPos(Pos);
      fb->SetPosDt(Vel);
      fb->SetAngVelParent(Omega);
      //printf("++> Center_body[%u]:[%f %f %f] \n", cb, float(fb->GetPos().x()), float(fb->GetPos().y()), float(fb->GetPos().z()));
    }
    //-Obtains: center, fvel, fomega.
    const tdouble3 center=TDouble3(fb->GetPos().x(),fb->GetPos().y(),fb->GetPos().z());
    const tfloat3  fvel=ToTFloat3(TDouble3(fb->GetPosDt().x(),fb->GetPosDt().y(),fb->GetPosDt().z()));
    const tfloat3  fomega=ToTFloat3(TDouble3(fb->GetAngVelParent().x(),fb->GetAngVelParent().y(),fb->GetAngVelParent().z()));
    //-Store output data.
    body->SetOutputData(center,fvel,fomega);
  }

  if(!err)RunState=RSTATE_Results;
  return(!err);
}

//==============================================================================
/// Establishes the variable coefficients to the link objects.
//==============================================================================
void DsChronoCpuSingle::SetVarLinkCoeff(){
  //-Set variable stiffness and damping
  for(unsigned ck=0; ck<ChData.GetLinkCount(); ck++)if(ChData.GetLink(ck)->GetVariableK() || ChData.GetLink(ck)->GetVariableC()){
    const JChLink *link=ChData.GetLink(ck);
    ChLinkBase *lk_ptr=(MphysicalSystem->SearchLink(ChData.GetLink(ck)->Name.c_str())).get();
    if(link->Type==JChLink::LK_Hinge){
      auto chlink=(ChLinkLockPointLine*)lk_ptr;
      ChLinkForce *force=&chlink->ForceRp();
      if(ChData.GetLink(ck)->GetVariableK())force->SetSpringCoefficient(link->GetStiffness());
      if(ChData.GetLink(ck)->GetVariableC())force->SetDampingCoefficient(link->GetDamping());
      chlink->SetForce_R(std::make_unique<ChLinkForce>(*force));
    }
    else if(link->Type==JChLink::LK_Spheric){
      auto chlink=(ChLinkLockSpherical*)lk_ptr;
      ChLinkForce *force=&chlink->ForceRp();
      if(ChData.GetLink(ck)->GetVariableK())force->SetSpringCoefficient(link->GetStiffness());
      if(ChData.GetLink(ck)->GetVariableC())force->SetDampingCoefficient(link->GetDamping());
      chlink->SetForce_R(std::make_unique<ChLinkForce>(*force));
    }
    else if(link->Type==JChLink::LK_PointLine){
      auto chlink=(ChLinkLockPointLine*)lk_ptr;
      ChLinkForce *force=&chlink->ForceRp();
      if(ChData.GetLink(ck)->GetVariableK())force->SetSpringCoefficient(link->GetStiffness());
      if(ChData.GetLink(ck)->GetVariableC())force->SetDampingCoefficient(link->GetDamping());
      chlink->SetForce_R(std::make_unique<ChLinkForce>(*force));
    }
    else if(link->Type==JChLink::LK_LinearSpring){
      auto chlink=(ChLinkTSDA*)lk_ptr;
      if(ChData.GetLink(ck)->GetVariableK())chlink->SetSpringCoefficient(link->GetStiffness());
      if(ChData.GetLink(ck)->GetVariableC())chlink->SetDampingCoefficient(link->GetDamping());
    }
    else fun::Run_ExceptioonFun(fun::PrintStr("The link type is not able to use variable coefficients object \'%s\'.",link->Name.c_str()));
  }
}

//==============================================================================
/// Saves header for forces for each body and link (ChronoLink_forces.csv, ChronoBody_forces.csv).
//==============================================================================
void DsChronoCpuSingle::SaveForcesHead(){
  if(ChData.GetBodyCount()){ //-Creating a file for body reactions to be written on during the run
    std::ofstream mfileo((DirOut+"ChronoBody_forces.csv").c_str());
    mfileo<<"Time;";
    auto myiter=MphysicalSystem->GetBodies().begin();
    while(myiter!=MphysicalSystem->GetBodies().end()){
      mfileo<<"Body_"<<(*myiter)->GetName()<<"_fx;fy;fz;mx;my;mz;";
      ++myiter;
    }
    mfileo<<"\n";
  }

  if(ChData.GetLinkCount()){ //-Creating a file for link reactions to be written on during the run
    std::ofstream mfileo((DirOut+"ChronoLink_forces.csv").c_str());
    mfileo<<"Time;";
    auto myiter=MphysicalSystem->GetLinks().begin();
    while(myiter!=MphysicalSystem->GetLinks().end()){
      mfileo<<"Link_"<<(*myiter)->GetName()<<"_fx;fy;fz;mx;my;mz;";
      ++myiter;
    }
    mfileo<<"\n";
  }
}

//==============================================================================
/// Saves forces for each body and link (ChronoLink_forces.csv, ChronoBody_forces.csv).
//==============================================================================
void DsChronoCpuSingle::SaveForces(){
  //- Writing body forces to file directly
  if(ChData.GetBodyCount()){
    std::ofstream mfileo((DirOut+"ChronoBody_forces.csv").c_str(),std::ios::app);
    mfileo<<MphysicalSystem->GetChTime()<<";";
    auto myiter=MphysicalSystem->GetBodies().begin();
    while(myiter!=MphysicalSystem->GetBodies().end()){
      auto force=(*myiter)->GetAccumulatedForce(0);
      auto torque=(*myiter)->GetAccumulatedTorque(0);
      mfileo<<force.x()<<";"<<force.y()<<";"<<force.z()<<";"<<torque.x()<<";"<<torque.y()<<";"<<torque.z()<<";";
      ++myiter;
    }
    mfileo<<"\n";
  }

  //- Writing link forces to file directly
  if(ChData.GetLinkCount()){
    std::ofstream mfileo((DirOut+"ChronoLink_forces.csv").c_str(),std::ios::app);
    mfileo<<MphysicalSystem->GetChTime()<<";";
    auto myiter=MphysicalSystem->GetLinks().begin();
    while(myiter!=MphysicalSystem->GetLinks().end()){
      auto force=(*myiter)->GetReaction2().force;
      auto torque = (*myiter)->GetReaction2().torque;
      mfileo<<force.x()<<";"<<force.y()<<";"<<force.z()<<";"<<torque.x()<<";"<<torque.y()<<";"<<torque.z()<<";";
      ++myiter;
    }
    mfileo<<"\n";
  }
}

//==============================================================================
/// Obtains positions of Spring link.
//==============================================================================
bool DsChronoCpuSingle::GetSpringLinkPositions(const std::string &linkname,tdouble3 &p1,tdouble3 &p2)const {
  bool err=true;
  //printf(":::=> GetSpringLinkPositions(%s)\n",linkname.c_str());
  std::shared_ptr<ChLinkBase> link=MphysicalSystem->SearchLink(linkname.c_str());
  if(link){
    //-Linear spring
    if(auto lktsda=std::dynamic_pointer_cast<ChLinkTSDA>(link)){
      ChVector3d pt1=lktsda->GetPoint1Abs();
      ChVector3d pt2=lktsda->GetPoint2Abs();
      p1=TDouble3(pt1.x(),pt1.y(),pt1.z());
      p2=TDouble3(pt2.x(),pt2.y(),pt2.z());
      err=false;
    }
    //-Coulomb damping
    else if(auto lkcoulomb=std::dynamic_pointer_cast<ChLinkCoulombDamping>(link)){
      ChVector3d pt1=lkcoulomb->GetPoint1Abs();
      ChVector3d pt2=lkcoulomb->GetPoint2Abs();
      p1=TDouble3(pt1.x(),pt1.y(),pt1.z());
      p2=TDouble3(pt2.x(),pt2.y(),pt2.z());
      err=false;
    }
  }
  else fun::Run_ExceptioonFun(fun::PrintStr("The SpringLink \'%s\' is missing.",linkname.c_str()));
  return(err);
}

//==============================================================================
/// Obtains RestLength of Spring link.
//==============================================================================
double DsChronoCpuSingle::GetSpringLinkRestLength(const std::string &linkname)const {
  double ret=0;
  //printf(":::=> GetSpringLinkPositions(%s)\n",linkname.c_str());
  std::shared_ptr<ChLinkBase> link=MphysicalSystem->SearchLink(linkname.c_str());
  if(link){
    if(auto lktsda=std::dynamic_pointer_cast<ChLinkTSDA>(link)) ret=lktsda->GetRestLength();
    else if(auto lkcoulomb=std::dynamic_pointer_cast<ChLinkCoulombDamping>(link)) ret=lkcoulomb->GetRestLength();
  }
  else fun::Run_ExceptioonFun(fun::PrintStr("The SpringLink \'%s\' is missing.",linkname.c_str()));
  return(ret);
}

//==============================================================================
/// Modifies RestLength of Spring link.
//==============================================================================
void DsChronoCpuSingle::SetSpringLinkRestLength(const std::string &linkname,double restlength)const {
  //printf(":::=> GetSpringLinkPositions(%s)\n",linkname.c_str());
  std::shared_ptr<ChLinkBase> link=MphysicalSystem->SearchLink(linkname.c_str());
  if(link){
    if(auto lktsda=std::dynamic_pointer_cast<ChLinkTSDA>(link)) lktsda->SetRestLength(restlength);
    else if(auto lkcoulomb=std::dynamic_pointer_cast<ChLinkCoulombDamping>(link))lkcoulomb->SetRestLength(restlength);
  }
  else fun::Run_ExceptioonFun(fun::PrintStr("The SpringLink \'%s\' is missing.",linkname.c_str()));
}

//==============================================================================
/// Obtains center of body.
//==============================================================================
bool DsChronoCpuSingle::GetBodyCenter(const std::string &bodyname,tdouble3 &pcen)const {
  bool err=true;
  //printf(":::=> GetBodyCenter(%s)\n",bodyname.c_str());
  auto body=MphysicalSystem->SearchBody(bodyname.c_str());
  if(body){
    pcen=TDouble3(body->GetPos().x(),body->GetPos().y(),body->GetPos().z());
    err=false;
  }
  else fun::Run_ExceptioonFun(fun::PrintStr("The body \'%s\' is missing.",bodyname.c_str()));
  return(err);
}