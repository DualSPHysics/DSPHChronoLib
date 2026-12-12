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

/// \file DsChronoCpu.cpp \brief Implements CPU Chrono backends.

#include "DSPHChronoLib.h"
#include "Functions.h"
#include "FunDSPHChrono.h"
#include "FeaBeams.h"

//-------- Physics dependencies ---------
#include "chrono/physics/ChBodyEasy.h"
#include "chrono/physics/ChSystemNSC.h"
#include "chrono/physics/ChSystemSMC.h"
#include "chrono/physics/ChContactMaterial.h"
#include "chrono/physics/ChLinkLock.h"

//-------- FEA dependencies ---------
#include "chrono/fea/ChMesh.h"
#include "chrono/fea/ChLoadsBeam.h"
#include "chrono/fea/ChContactSurfaceNodeCloud.h"
#include "chrono/fea/ChLinkNodeRotFrame.h"
#include "chrono/fea/ChLinkNodeHinge.h"
#include "chrono/fea/ChContactSurfaceMesh.h"
#include "chrono/physics/ChLoadContainer.h"

//-------- Solver dependencies ---------
#include "chrono/solver/ChSolverBB.h"
#include "chrono/solver/ChIterativeSolverLS.h"

//-------- Core dependencies ---------
#include "chrono/core/ChVector3.h"
#include "chrono/core/ChQuaternion.h"

#include <cmath>
#include <string>
#include <fstream>
#include <sstream>
#include <omp.h>
#include <memory>
#include <memory.h>
#include <vector>
#include <cstdlib>

//-Use the namespace of Chrono.
using namespace ::chrono;
using namespace ::chrono::fea;

//-------------------------------------------------------------------------------------
/// -----------------------------DsChronoCpuBase---------------------------------------
//-------------------------------------------------------------------------------------

//==============================================================================
/// Constructor with an existing Chrono system.
//==============================================================================
DsChronoCpuBase::DsChronoCpuBase(const JChronoData &chdata,ChSystem *system,bool multicorebackend)
  : DSPHChronoLib(chdata),MphysicalSystem(system),UseMulticoreBackend(multicorebackend){

  if(!MphysicalSystem)fun::Run_ExceptioonFun("Chrono physical system was not created.");

  OmpThreads=fdsch::SafeChronoThreadCount(OmpThreads);

  if(!UseMulticoreBackend)
    MphysicalSystem->SetCollisionSystemType(ChCollisionSystem::Type::BULLET);
  MphysicalSystem->SetGravitationalAcceleration(ChVector3d(0.0,0.0,0.0)); //-Gravity force already coming from DPSH
  MphysicalSystem->SetNumThreads(OmpThreads);

  if(!UseMulticoreBackend){
    const std::shared_ptr<ChSolver> solver=fdsch::CreateChronoSolver(SolverIx);
    if(solver)MphysicalSystem->SetSolver(solver);
    else fun::Run_ExceptioonFun("Chrono solver type is not supported.");
  }

  //-Set time stepper type
  MphysicalSystem->SetTimestepperType(fdsch::GetChronoTimestepper(TimeStepperIx));

  const double maxpenspeed=ChData.GetMaxPenetrationRecoverySpeed();
  const double maxpenspeedeff=(maxpenspeed>=0? maxpenspeed: 0.1);
  MphysicalSystem->SetMaxPenetrationRecoverySpeed(maxpenspeedeff);
  ChData.SetMaxPenetrationRecoverySpeed(maxpenspeedeff);

  if(MphysicalSystem->GetSolver() && MphysicalSystem->GetSolver()->IsIterative()){
    auto isolver=MphysicalSystem->GetSolver()->AsIterative();
    if(ChData.GetSolverMaxIterations()>0)isolver->SetMaxIterations(ChData.GetSolverMaxIterations());
    if(ChData.GetSolverTolerance()>0)isolver->SetTolerance(ChData.GetSolverTolerance());
  }

  //- Configures collision defaults.
  //  These defaults affect only collision shapes created after these calls.
  //  Do not use Dp directly as envelope/margin: for Multicore this produced
  //  an additional inflation on top of CollisionCoef and caused early/unstable contacts.
  const double contactlength=fdsch::PositiveCollisionLength(ChData);
  ChCollisionModel::SetDefaultSuggestedEnvelope(contactlength);
  ChCollisionModel::SetDefaultSuggestedMargin(0.1*contactlength);
  if(UseSmc){
    //-Chrono default is 0.1.  The previous value 1.0 is too large for small-scale DSPH cases.
    const double effective_radius=std::max(ChData.GetDp(),contactlength);
    ChCollisionInfo::SetDefaultEffectiveCurvatureRadius(effective_radius>0.0? effective_radius: 0.1);
  }
}

//==============================================================================
/// Destructor.
//==============================================================================
DsChronoCpuBase::~DsChronoCpuBase(){
  delete MphysicalSystem;
  MphysicalSystem=NULL;
}

//==============================================================================
/// Loads data for bodies and configures objects.
//==============================================================================
void DsChronoCpuBase::Config(std::string dirout,bool svdata,bool simulate2d){
  //PrintLicense();

  DirOut=dirout;
  Simulate2D=simulate2d;
  CollisionCoef=fdsch::PositiveCollisionLength(ChData);

  //<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
  //-Add mesh to the system
  if(UseFea){
    auto mesh=FeaBeamsObj->GetGbMesh();
    //-Initialize the mesh
    mesh->SetAutomaticGravity(ChData.GetUseGravity());
    if(ChData.GetUseGravity()) mesh->SetGravity(fdsch::Real3ToChVec(ChData.GetGravity()));
    MphysicalSystem->AddMesh(mesh);   //-Add the mesh to the system
    if(!MphysicalSystem->SearchMesh(FeaBeamsObj->ClassName.c_str()))fun::Run_ExceptioonFun(fun::PrintStr("The mesh of the FEA bodies is missing."));
  }

  //-Loop for chrono fea nodes
  if(UseFea && ChData.GetNodeCount()) FeaBeamsObj->ConfigNodes(ChData);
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
    if(link->Type!=JChLink::LK_Free             && link->Type!=JChLink::LK_Hinge        
       &&link->Type!=JChLink::LK_Pulley         && link->Type!=JChLink::LK_Spheric     
       &&link->Type!=JChLink::LK_PointLine      && link->Type!=JChLink::LK_LinearSpring
       &&link->Type!=JChLink::LK_CoulombDamping && link->Type!=JChLink::LK_PointFrame
       &&link->Type!=JChLink::LK_FeaHinge) fun::Run_ExceptioonFun("Type of link is invalid.");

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
      auto mylink=std::make_shared<ChLinkLockFree>();
      const tdouble3 sldvector=fdsch::VecUnitary(linktype->GetSlidingVector());
      tdouble3 rotpoint=linktype->GetRotPoint();
      if(DG)printf("++> rotpoint:[%f %f %f] \n",rotpoint.x,rotpoint.y,rotpoint.z);
      //const tdouble3 rotvector=VecUnitary(linktype->GetRotVector());
      if(DG)printf("++> sldvector:[%f %f %f] \n",sldvector.x,sldvector.y,sldvector.z);
      //if(DG)printf("++> rotvector:[%f %f %f] \n",rotvector.x,rotvector.y,rotvector.z);
      ChVector3d rev_point(rotpoint.x,rotpoint.y,rotpoint.z); // rotation point				
      mylink->Initialize(fb0,fb1,ChFrame<>(rev_point)); 
      mylink->SetName(linktype->Name);
      if(DG)printf("++> link was initialized ok \n");
      //-Force actuators
      ConfigForceActuator(linktype,mylink.get());
      MphysicalSystem->AddLink(mylink);
    }
    if(link->Type==JChLink::LK_Hinge){
      const JChLinkHinge* linktype=(const JChLinkHinge*)link;
      if(DG)printf("++> hinge was well selected \n");
      auto mylink=std::make_shared<ChLinkLockRevolute>();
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
      mylink->Initialize(fb0,fb1,ChFrame<>(rev_point,QuatFromAngleAxis(ang,rotvec)));
      mylink->SetName(linktype->Name);
      if(DG)printf("++> link was initialized ok \n");
      //-Force actuators
      ConfigForceActuator(linktype,mylink.get());
      MphysicalSystem->AddLink(mylink);
    }
    if(link->Type==JChLink::LK_Spheric){
      const JChLinkSpheric* linktype=(const JChLinkSpheric*)link;
      auto mylink=std::make_shared<ChLinkLockSpherical>();
      const tdouble3 rotpoint=linktype->GetRotPoint();
      ChVector3d rev_point(rotpoint.x,rotpoint.y,rotpoint.z); // rotation point
      mylink->Initialize(fb0,fb1,ChFrame<>(rev_point));
      mylink->SetName(linktype->Name);
      //-Force actuators
      ConfigForceActuator(linktype,mylink.get());
      MphysicalSystem->AddLink(mylink);
    }
    if(link->Type==JChLink::LK_PointLine){
      const JChLinkPointLine* linktype=(const JChLinkPointLine*)link;
      const int nlk=(linktype->GetRotVector()==TDouble3(0)?1:(linktype->GetRotVector2()==TDouble3(0)?2:3));
      for(int clk=0; clk<nlk; clk++){
        auto mylink=std::make_shared<ChLinkLockPointLine>(); //-this stupid thing has the xx axis as default, because of reasons. 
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
        mylink->Initialize(fb0,fb1,ChFrame<>(rev_point,QuatFromAngleAxis(ang,rotvec)));
        std::string linkname=linktype->Name;
        if(clk==1)linkname=linkname+"_AUTO";
        if(clk==2)linkname=linkname+"_AUTO2";
        mylink->SetName(linkname);
        //-Force actuators
        ConfigForceActuator(linktype,mylink.get());
        MphysicalSystem->AddLink(mylink);
      }
    }
    if(link->Type==JChLink::LK_Pulley){
      const JChLinkPulley* linktype=(const JChLinkPulley*)link;
      if(DG)printf("++> hinge was well selected \n");
      auto mylink=std::make_shared<ChLinkLockPulley>();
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
      mylink->Initialize(fb0,fb1,ChFrame<>(VNULL,QuatFromAngleAxis(ang,rotvec)));
      mylink->SetFrameShaft1(ChFrame<>(VNULL,QuatFromAngleAxis(ang,rotvec)));
      mylink->SetFrameShaft2(ChFrame<>(VNULL,QuatFromAngleAxis(ang,rotvec)));
      mylink->SetRadius1(linktype->GetRadius());
      mylink->SetRadius2(linktype->GetRadius2());
      //mylink->Set_checkphase(true); // synchro belts don't tolerate slipping: this avoids it as numerical errors accumulate.
      mylink->SetName(linktype->Name);
      if(DG)printf("++> link was initialized ok \n");
      MphysicalSystem->AddLink(mylink);
    }
    if(link->Type==JChLink::LK_LinearSpring){
      const JChLinkLinearSpring* linktype=(const JChLinkLinearSpring*)link;
      //MySpringForce force;
      auto mylink=std::make_shared<ChLinkTSDA>(); //-this one needes 2 points.
      const tdouble3 pointfb0=linktype->GetPointfb0();
      const tdouble3 pointfb1=linktype->GetPointfb1();
      ChVector3d point0(pointfb0.x,pointfb0.y,pointfb0.z); // point in fb0
      ChVector3d point1(pointfb1.x,pointfb1.y,pointfb1.z); // point in fb1			
      mylink->Initialize(fb0,fb1,false,point0,point1);
      mylink->SetRestLength(linktype->GetRestLength());
      mylink->SetName(linktype->Name);
      mylink->SetSpringCoefficient(linktype->GetStiffness());
      mylink->SetDampingCoefficient(linktype->GetDamping());
      //mylink->Set_SpringCallback(&force);
      MphysicalSystem->AddLink(mylink);
    }
    if(link->Type==JChLink::LK_CoulombDamping){
      const JChLinkCoulombDamping* linktype=(const JChLinkCoulombDamping*)link;
      //MySpringForce force;
      auto mylink=std::make_shared<ChLinkCoulombDamping>(); //-this one needes 2 points.
      const tdouble3 pointfb0=linktype->GetPointfb0();
      const tdouble3 pointfb1=linktype->GetPointfb1();
      ChVector3d point0(pointfb0.x,pointfb0.y,pointfb0.z); // point in fb0
      ChVector3d point1(pointfb1.x,pointfb1.y,pointfb1.z); // point in fb1			
      mylink->Initialize(fb0,fb1,false,point0,point1,linktype->GetCoulombDamping());
      mylink->SetRestLength(linktype->GetRestLength());
      mylink->SetName(linktype->Name);
      mylink->SetSpringCoefficient(0); //Not used for CoulombDamping
      mylink->SetDampingCoefficient(0); //Not used for CoulombDamping
      //mylink->Set_SpringCallback(&force);
      MphysicalSystem->AddLink(mylink);
    }
    //<vs_chronofea_ini>
  #ifndef DISABLE_CHRONO_FEA
    if(link->Type==JChLink::LK_PointFrame){
      const JChLinkPointFrame* linktype=(const JChLinkPointFrame*)link;
      //-Get link bodies
      const JChBody    *b=ChData.GetBody(linktype->IdBody1);
      const JChNodeFea *node=ChData.GetNodeFeaByRef(linktype->NodeRef);
      //-Check that one of them is a FEA element
      if(!b) fun::Run_ExceptioonFun("IdBody of LK_PointFrame is missing.");
      //-Get Chrono objects
      auto chbody=MphysicalSystem->SearchBody(b->IdName.c_str());
      if(!node || !chbody) fun::Run_ExceptioonFun("The elements of LK_PointFrame are missing.");
      //-Get nodes from mesh
      auto mesh=FeaBeamsObj->GetGbMesh();
      //if(!MphysicalSystem->SearchMesh(b1->IdName.c_str()) || !mesh)fun::Run_ExceptioonFun(fun::PrintStr("The mesh of BodyFea \"%s\" is missing.",b1->IdName.c_str()));
      if(!MphysicalSystem->SearchMesh(FeaBeamsObj->ClassName.c_str()) || !mesh)fun::Run_ExceptioonFun(fun::PrintStr("The mesh of BodyFea \"%s\" is missing.",b->IdName.c_str()));
      auto chnode=fdsch::GetFeaNodeByRef(node->GetRef(),mesh->GetNodes());
      if(!chnode)fun::Run_ExceptioonFun(fun::PrintStr("FeaNode ref=%d does not exist.",node->GetRef()));  
      //-Get rot point
      const tdouble3 rotpoint=linktype->GetRotPoint();
      //-Configure elements to attach
      if(auto mnode=std::dynamic_pointer_cast<ChNodeFEAxyzrot>(chnode)){
        auto mylink=std::make_shared<ChLinkNodeRotFrame>(); //-this one needs a FEA node and a body.
        //-Configure point where the elements will be attached
        if(rotpoint==TDouble3(DBL_MAX)) mylink->Initialize(mnode,chbody);
        else  {
          ChVector3d chpoint(rotpoint.x,rotpoint.y,rotpoint.z);
          mylink->Initialize(mnode,chbody,&chpoint);
        }
        mylink->SetName(linktype->Name);
        MphysicalSystem->Add(mylink);
      }
      else fun::Run_ExceptioonFun(fun::PrintStr("Could not obtain the Node %d of FEA element %s.",node->GetRef(),b->IdName.c_str()));
    }
    if(link->Type==JChLink::LK_FeaHinge){
      const JChLinkFeaHinge* linktype=(const JChLinkFeaHinge*)link;
      const JChBody    *b=(link->GetBodyRefCount()? link->GetBodyRef(0): NULL);
      const JChNodeFea *node=ChData.GetNodeFeaByRef(linktype->NodeRef);
      //-Check that one of them is a FEA element
      if(!b) fun::Run_ExceptioonFun("IdBody of LK_FeaHinge is missing.");
      if(!node) fun::Run_ExceptioonFun("The FEA node of LK_FeaHinge is missing.");
      //-Get Chrono objects
      auto chbody=MphysicalSystem->SearchBody(b->IdName.c_str());
      if(!chbody) fun::Run_ExceptioonFun(fun::PrintStr("Body \"%s\" of LK_FeaHinge does not exist.",b->IdName.c_str()));
      //-Get nodes from mesh
      auto mesh=FeaBeamsObj->GetGbMesh();
      if(!mesh || !MphysicalSystem->SearchMesh(FeaBeamsObj->ClassName.c_str()))
        fun::Run_ExceptioonFun(fun::PrintStr("The mesh of BodyFea \"%s\" is missing.",b->IdName.c_str()));
      auto chnode=fdsch::GetFeaNodeByRef(node->GetRef(),mesh->GetNodes());
      if(!chnode) fun::Run_ExceptioonFun(fun::PrintStr("FeaNode ref=%d does not exist.",node->GetRef()));
      auto mnode=std::dynamic_pointer_cast<ChNodeFEAxyzrot>(chnode);
      if(!mnode) fun::Run_ExceptioonFun(fun::PrintStr("Could not obtain the xyzrot Node %d of FEA element %s.",node->GetRef(),b->IdName.c_str()));
      //-Use the real position of the Chrono node.
      const ChVector3d nodepos=mnode->GetPos();
      if(!std::isfinite(nodepos.x()) ||
         !std::isfinite(nodepos.y()) ||
         !std::isfinite(nodepos.z())) fun::Run_ExceptioonFun(fun::PrintStr("NaN/Inf position in FEA node ref=%d.",node->GetRef()));

      //-RotPoint: if it is not defined, use the node position.
      const tdouble3 rp=linktype->GetRotPoint();
      const bool use_node_pos=(
        std::fabs(rp.x)>1e100 || std::fabs(rp.y)>1e100 || std::fabs(rp.z)>1e100 ||
        !std::isfinite(rp.x)  || !std::isfinite(rp.y)  || !std::isfinite(rp.z)
        );
      const ChVector3d chpoint=use_node_pos? nodepos: ChVector3d(rp.x,rp.y,rp.z);
      if(!std::isfinite(chpoint.x()) ||
         !std::isfinite(chpoint.y()) ||
         !std::isfinite(chpoint.z())) fun::Run_ExceptioonFun(fun::PrintStr("Invalid RotPoint in LK_FeaHinge \"%s\".",linktype->Name.c_str()));
      //-The hinge point must be coincident with the node position, otherwise the constraint will be inconsistent.
      const double dist_node_hinge=(chpoint-nodepos).Length();
      if(dist_node_hinge>1e-5) fun::Run_ExceptioonFun(fun::PrintStr(
          "LK_FeaHinge \"%s\" invalid geometry: RotPoint does not match FEA node ref=%d. dist=%g. "
          "Use the node at the hinge or change rotpoint.",
          linktype->Name.c_str(),node->GetRef(),dist_node_hinge));
      //-Validate hinge axis.
      const tdouble3 rv=linktype->GetRotVector();
      const double rvnorm2=rv.x*rv.x + rv.y*rv.y + rv.z*rv.z;
      if(!std::isfinite(rvnorm2) || rvnorm2<1e-24) fun::Run_ExceptioonFun(fun::PrintStr(
        "Invalid RotVector in LK_FeaHinge \"%s\".",linktype->Name.c_str()));
      //-Hinge frame: the origin is the hinge point, and the Z axis is the rotation axis. The X and Y axes are arbitrary orthogonal directions. 
      const ChFrame<> hinge_frame(chpoint,fdsch::HingeRotFromZAxis(linktype->GetRotVector()));
      auto mylink = std::make_shared<ChLinkNodeHinge>();
      mylink->Initialize(mnode,chbody,hinge_frame);
      mylink->SetName(linktype->Name);
      if (linktype->GetUseRotConst()) {
        mylink->SetRotStiffness(linktype->GetStiffness());
        mylink->SetRotDamping(linktype->GetDamping());
      }
      MphysicalSystem->Add(mylink);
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
void DsChronoCpuBase::ConfigFloating(const JChBody* body){
  if(!body->GetUseFea()){ //-Not Use FEA objects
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
    auto RigBody=fdsch::CreateRigidMeshBody(objname,1000,collide,material,CollisionCoef);
    //if mesh is not read, it still creates a body object
    MphysicalSystem->Add(RigBody);  //Added to chrono scene
    ChMatrix33<> global_csys(1); //-global coord system
    RigBody->SetFrameCOMToRef(ChFrame<>(COG,global_csys)); //setting the COG according to DSPH, not by mesh baricenter
    RigBody->SetMass(mass);
    RigBody->SetInertiaXX(ChVector3d(inertiaf.a11,inertiaf.a22,inertiaf.a33));
    RigBody->SetInertiaXY(ChVector3d(inertiaf.a12,inertiaf.a13,inertiaf.a23));
    RigBody->SetName(body->IdName);
    RigBody->SetFixed(false);
    RigBody->AddAccumulator();
    //-Apply the initial imposed velocity.
    ApplyInitialVel(*body,RigBody.get());
  }
  //<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
  else if(UseFea && body->GetUseFea())ConfigFea(body);
#endif
  //<vs_chronofea_end>
}

//<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
//==============================================================================
/// Configures Finite Element Analysis bodies
//==============================================================================
void DsChronoCpuBase::ConfigFea(const JChBody* body){
  //-For FEA objects
  ConfigureBodyFea(body,ChData.GetDp());
  //-Configures the feabeam
  FeaBeam *feabeam=FeaBeamsObj->GetFeaBeam(body->IdName); //-Gets the feabeam by IdName
  const JChBodyFea bodyfea=*(JChBodyFea*)body;
  std::shared_ptr<ChContactMaterial> material=nullptr;
  //Need to attribute collision parameters
  if(ChData.GetUseCollision()){
    material=ConfigSurfaceBody(*body);
    if(!material)fun::Run_ExceptioonFun(fun::PrintStr("Cannot activate collisions when the material is undefined (mkbound=%u).",body->MkBound));
    ConfigContactMethod(bodyfea.GetCollisionMode(),material,FeaBeamsObj->GetGbMesh(),feabeam->GetNodes(),feabeam->GetPointR());
  }

  //-For Linear loads
  if(feabeam && feabeam->GetUseLinLoads())MphysicalSystem->Add(feabeam->GetLoadContainer()); //Stores the container for linear loads
}
#endif
//<vs_chronofea_end>

//==============================================================================
/// Configures fixed bodies
//==============================================================================
void DsChronoCpuBase::ConfigFixed(const JChBody *body){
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
  auto RigBound=fdsch::CreateRigidMeshBody(objname,1000,collide,material,CollisionCoef);
  //if mesh is not read, it still creates a body object
  MphysicalSystem->Add(RigBound);  //Added to chrono scene
  RigBound->SetName(body->IdName);
  RigBound->SetFixed(true);
  RigBound->AddAccumulator();
}

//==============================================================================
/// Configures moving bodies
//==============================================================================
void DsChronoCpuBase::ConfigMoving(const JChBody *body){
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
  auto MovBound=fdsch::CreateRigidMeshBody(objname,1000,collide,material,CollisionCoef);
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
void DsChronoCpuBase::ConfigInertia(){
  for(unsigned cb=0; cb<ChData.GetBodyCount(); cb++){
    const JChBody* body=ChData.GetBody(cb);
    if(body->Type==JChBody::BD_Floating && !body->GetUseFea()) { 
      const tmatrix3f inertiaf=ToTMatrix3f(body->GetInertia());
      auto fb=MphysicalSystem->SearchBody(body->IdName.c_str());
      fb->SetInertiaXX(ChVector3d(inertiaf.a11,inertiaf.a22,inertiaf.a33));
      fb->SetInertiaXY(ChVector3d(inertiaf.a12,inertiaf.a13,inertiaf.a23));
    }
  } //all bodies are created in chrono
}

//==============================================================================
/// Compute a given timestep for the full chrono physical system
//==============================================================================
bool DsChronoCpuBase::RunChrono(double targettime,double sph_dt,bool predictor){
  bool err=false;

  if(LastChDt==0){
    const double stepstart=targettime-sph_dt;
    const double chronotime=MphysicalSystem->GetChTime();
    const double ftpause=ChData.GetFtPause();
    const double timetol=1e-12;
    if(!std::isfinite(stepstart) || !std::isfinite(chronotime))
      fun::Run_ExceptioonFun("Invalid Chrono or SPH time at the start of the coupled step.");
    //-A fresh system or a restart saved during FtPause has not advanced Chrono.
    //-Start at the first active SPH step, which can begin strictly after FtPause.
    if(chronotime==0 && ftpause>0 && stepstart+timetol>=ftpause)
      MphysicalSystem->SetChTime(stepstart);
    else if(std::abs(chronotime-stepstart)>timetol)
      fun::Run_ExceptioonFun(fun::PrintStr("Chrono clock does not match the SPH step start (Chrono=%.17g s, SPH=%.17g s).",chronotime,stepstart));
  }

  //-Manages moving objects.
  for(unsigned cb=0;cb<ChData.GetBodyCount()&&!err;cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Moving && !ChData.GetBody(cb)->GetUseFea()){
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
        if(DG)printf("DsChronoCpuBase::RunChrono--> targettime:%f  dt:%f  MotionDt:%f  %s.vlin:(%f,%f,%f)\n",targettime,sph_dt,body->GetMotionDt(),body->IdName.c_str(),vlin.x,vlin.y,vlin.z);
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
  for(unsigned cb=0;cb<ChData.GetBodyCount()&&!err; cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Floating && !ChData.GetBody(cb)->GetUseFea()){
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
  else if(ChData.GetBody(cb)->Type==JChBody::BD_Floating && UseFea && ChData.GetBody(cb)->GetUseFea()){ //-For Finite Elements Analysis
    auto feabeam=FeaBeamsObj->GetFeaBeam(ChData.GetBody(cb)->IdName);
    feabeam->TransferForces(ChData.GetBody(cb)->GetScaleForce());
  }
#endif
  //<vs_chronofea_end>
  //-Establishes the variable coefficients to the link objects.
  if(ChData.GetUseVarLinkCoeff())SetVarLinkCoeff();

  //-PERFORM SIMULATION UP TO chronoTime
  double ch_dt=GetVariableDt(sph_dt);
  MphysicalSystem->DoFrameDynamics(targettime,ch_dt);

  //-Clear motion data of moving bodies (it is important when body stop).
  if(!predictor){
    for(unsigned cb=0;cb<ChData.GetBodyCount()&&!err;cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Moving)((JChBodyMoving*)ChData.GetBody(cb))->ResetMotion();
  }
  //<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA 
  //-Writing data back to the FEA bodies in DSPH
  if(UseFea)for(unsigned cb=0;cb<ChData.GetBodyCount() && !err;cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Floating && UseFea && ChData.GetBody(cb)->GetUseFea()){ //-For Finite Elements Analysis
    auto feabeam=FeaBeamsObj->GetFeaBeam(ChData.GetBody(cb)->IdName);
    feabeam->TransferData(sph_dt);
  }
#endif
  //<vs_chronofea_end>

  //-Writing data back to the floating bodies in DSPH
  for(unsigned cb=0;cb<ChData.GetBodyCount()&&!err;cb++)if(ChData.GetBody(cb)->Type==JChBody::BD_Floating && !ChData.GetBody(cb)->GetUseFea()){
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
/// Computes the variable timestep according to the user configuration and the 
/// current state of the system.  It is important to note that this function is 
/// called at each iteration of the simulation, so it should be as efficient 
//==============================================================================
double DsChronoCpuBase::GetVariableDt(double dt){
  unsigned substeps=1;
  const JChronoData::StSubstep subcfg=ChData.GetSubstep();
  if(subcfg.Enabled && dt>0){
    if(subcfg.MaxDt>0 && dt>subcfg.MaxDt)substeps=unsigned(std::ceil(dt/subcfg.MaxDt));
    if(!subcfg.Adaptive && subcfg.MaxSteps>substeps)substeps=subcfg.MaxSteps;
    if(subcfg.Adaptive){
      double vmax=0;
      double wmax=0;
      auto bit=MphysicalSystem->GetBodies().begin();
      while(bit!=MphysicalSystem->GetBodies().end()){
        const ChVector3d v=(*bit)->GetPosDt();
        const ChVector3d w=(*bit)->GetAngVelParent();
        const double vn=std::sqrt(v.x()*v.x()+v.y()*v.y()+v.z()*v.z());
        const double wn=std::sqrt(w.x()*w.x()+w.y()*w.y()+w.z()*w.z());
        if(vn>vmax)vmax=vn;
        if(wn>wmax)wmax=wn;
        ++bit;
      }
    #ifndef DISABLE_CHRONO_FEA
      if(UseFea && FeaBeamsObj){
        auto nodelist=FeaBeamsObj->GetFeaNodeList();
        for(unsigned n=0;n<unsigned(nodelist.size());n++){
          const ChVector3d v=nodelist[n]->GetPosDt();
          const ChVector3d w=nodelist[n]->GetAngVelParent();
          const double vn=std::sqrt(v.x()*v.x()+v.y()*v.y()+v.z()*v.z());
          const double wn=std::sqrt(w.x()*w.x()+w.y()*w.y()+w.z()*w.z());
          if(vn>vmax)vmax=vn;
          if(wn>wmax)wmax=wn;
        }
      }
    #endif
      const double dp=ChData.GetDp();
      const double maxdisp=(subcfg.MaxDispDp>0 && dp>0? subcfg.MaxDispDp*dp: 0);
      if(maxdisp>0 && vmax>0){
        const unsigned ndisp=unsigned(std::ceil(dt*vmax/maxdisp));
        if(ndisp>substeps)substeps=ndisp;
      }
      if(subcfg.MaxRot>0 && wmax>0){
        const unsigned nrot=unsigned(std::ceil(dt*wmax/subcfg.MaxRot));
        if(nrot>substeps)substeps=nrot;
      }
    }
    if(subcfg.MaxSteps>0 && substeps>subcfg.MaxSteps)substeps=subcfg.MaxSteps;
    if(substeps<1)substeps=1;
  }
  LastChDt=(substeps>1? dt/double(substeps): dt);
  LastChSubsteps=substeps;
  return LastChDt;
}

//==============================================================================
/// Establishes the variable coefficients to the link objects.
//==============================================================================
void DsChronoCpuBase::SetVarLinkCoeff(){
  //-Set variable stiffness and damping
  for(unsigned ck=0; ck<ChData.GetLinkCount(); ck++)if(ChData.GetLink(ck)->GetVariableK() || ChData.GetLink(ck)->GetVariableC()){
    const JChLink *link=ChData.GetLink(ck);
    if(link->Type==JChLink::LK_Free || link->Type==JChLink::LK_Hinge || link->Type==JChLink::LK_Spheric){
      ChLinkBase *lk_ptr=(MphysicalSystem->SearchLink(link->Name.c_str())).get();
      if(!lk_ptr)fun::Run_ExceptioonFun(fun::PrintStr("The link object \'%s\' is missing.",link->Name.c_str()));
      auto chlink=(ChLinkLock*)lk_ptr;
      ChLinkForce* force=&chlink->ForceRp();
      if(link->GetVariableK())force->SetSpringCoefficient(link->GetStiffness());
      if(link->GetVariableC())force->SetDampingCoefficient(link->GetDamping());
      chlink->SetForce_R(fdsch::MakeUniqueCopy<ChLinkForce>(*force));
    }
    else if(link->Type==JChLink::LK_PointLine){
      const JChLinkPointLine* linktype=(const JChLinkPointLine*)link;
      const int nlk=(linktype->GetRotVector()==TDouble3(0)?1:(linktype->GetRotVector2()==TDouble3(0)?2:3));
      for(int clk=0; clk<nlk; clk++){
        std::string linkname=link->Name;
        if(clk==1)linkname=linkname+"_AUTO";
        if(clk==2)linkname=linkname+"_AUTO2";
        ChLinkBase* lk_ptr=(MphysicalSystem->SearchLink(linkname.c_str())).get();
        if(!lk_ptr)fun::Run_ExceptioonFun(fun::PrintStr("The link object \'%s\' is missing.",linkname.c_str()));
        auto chlink=(ChLinkLock*)lk_ptr;
        ChLinkForce* force=&chlink->ForceRp();
        if(link->GetVariableK())force->SetSpringCoefficient(link->GetStiffness());
        if(link->GetVariableC())force->SetDampingCoefficient(link->GetDamping());
        chlink->SetForce_R(fdsch::MakeUniqueCopy<ChLinkForce>(*force));
      }
    }
    else if(link->Type==JChLink::LK_LinearSpring){
      ChLinkBase *lk_ptr=(MphysicalSystem->SearchLink(link->Name.c_str())).get();
      if(!lk_ptr)fun::Run_ExceptioonFun(fun::PrintStr("The link object \'%s\' is missing.",link->Name.c_str()));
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
void DsChronoCpuBase::SaveForcesHead(){
  if(ChData.GetBodyCount()){ //-Creating a file for body reactions to be written on during the run
    std::ofstream mfileo((DirOut+"ChronoBody_forces.csv").c_str());
    mfileo<<"Time;chrono_dt;chrono_substeps;";
    auto myiter=MphysicalSystem->GetBodies().begin();
    while(myiter!=MphysicalSystem->GetBodies().end()){
      mfileo<<"Body_"<<(*myiter)->GetName()<<"_f.x [N];f.y [N];f.z [N];"
        <<"m.x [N m];m.y [N m];m.z [N m];";
      mfileo<<"contact_f.x [N];contact_f.y [N];contact_f.z [N];"
        <<"contact_m.x [N m];contact_m.y [N m];contact_m.z [N m];";
      ++myiter;
    }
    mfileo<<"\n";
  }

  if(ChData.GetLinkCount()){ //-Creating a file for link reactions to be written on during the run
    std::ofstream mfileo((DirOut+"ChronoLink_forces.csv").c_str());
    mfileo<<"Time;chrono_dt;chrono_substeps;";
    auto myiter=MphysicalSystem->GetLinks().begin();
    while(myiter!=MphysicalSystem->GetLinks().end()){
      mfileo<<"Link_"<<(*myiter)->GetName()<<"_f.x [N];f.y [N];f.z [N];"
        <<"m.x [N m];m.y [N m];m.z [N m];";
      ++myiter;
    }
    mfileo<<"\n";
  }
}

//==============================================================================
/// Saves forces for each body and link (ChronoLink_forces.csv, ChronoBody_forces.csv).
//==============================================================================
void DsChronoCpuBase::SaveForces(){
  //- Writing body forces to file directly
  if(ChData.GetBodyCount()){
    std::ofstream mfileo((DirOut+"ChronoBody_forces.csv").c_str(),std::ios::app);
    mfileo<<MphysicalSystem->GetChTime()<<";"<<LastChDt<<";"<<LastChSubsteps<<";";
    auto myiter=MphysicalSystem->GetBodies().begin();
    while(myiter!=MphysicalSystem->GetBodies().end()){
      auto force=(*myiter)->GetAccumulatedForce(0);
      auto torque=(*myiter)->GetAccumulatedTorque(0);
      mfileo<<force.x()<<";"<<force.y()<<";"<<force.z()<<";"<<torque.x()<<";"<<torque.y()<<";"<<torque.z()<<";";
      const auto contactforce=(*myiter)->GetContactForce();
      const auto contactmoment=(*myiter)->GetContactTorque();
      mfileo<<contactforce.x()<<";"<<contactforce.y()<<";"<<contactforce.z()<<";"
        <<contactmoment.x()<<";"<<contactmoment.y()<<";"<<contactmoment.z()<<";";
      ++myiter;
    }
    mfileo<<"\n";
  }

  //- Writing link forces to file directly
  if(ChData.GetLinkCount()){
    std::ofstream mfileo((DirOut+"ChronoLink_forces.csv").c_str(),std::ios::app);
    mfileo<<MphysicalSystem->GetChTime()<<";"<<LastChDt<<";"<<LastChSubsteps<<";";
    auto myiter=MphysicalSystem->GetLinks().begin();
    while(myiter!=MphysicalSystem->GetLinks().end()){
      auto force=(*myiter)->GetReaction2().force;
      auto torque=(*myiter)->GetReaction2().torque;
      mfileo<<force.x()<<";"<<force.y()<<";"<<force.z()<<";"<<torque.x()<<";"<<torque.y()<<";"<<torque.z()<<";";
      ++myiter;
    }
    mfileo<<"\n";
  }
}

//==============================================================================
/// Obtains positions of Spring link.
//==============================================================================
bool DsChronoCpuBase::GetSpringLinkPositions(const std::string &linkname
  ,tdouble3 &p1,tdouble3 &p2)const {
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
double DsChronoCpuBase::GetSpringLinkRestLength(const std::string &linkname)const {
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
void DsChronoCpuBase::SetSpringLinkRestLength(const std::string &linkname,double restlength)const {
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
bool DsChronoCpuBase::GetBodyCenter(const std::string &bodyname,tdouble3 &pcen)const {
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

//==============================================================================
/// Saves Chrono rigid body state for DualSPHysics restart.
//==============================================================================
void DsChronoCpuBase::GetRestartState(double& chtime,unsigned bodycount
  ,unsigned* types,unsigned* mkbounds,tdouble3* pos,double* rot,tdouble3* vel
  ,tdouble3* omega)const
{
  if(bodycount!=ChData.GetBodyCount())
    fun::Run_ExceptioonFun("Chrono restart body count does not match.");
  chtime=MphysicalSystem->GetChTime();
  for(unsigned cb=0;cb<bodycount;cb++){
    const JChBody* body=ChData.GetBody(cb);
    if(body->GetUseFea()) {
      types[cb]=unsigned(body->Type);
      mkbounds[cb]=unsigned(body->MkBound);
      pos[cb]=TDouble3(0);
      rot[cb*4+0]=1; rot[cb*4+1]=0; rot[cb*4+2]=0; rot[cb*4+3]=0;
      vel[cb]=TDouble3(0);
      omega[cb]=TDouble3(0);
      continue;
    }
    auto chbody=MphysicalSystem->SearchBody(body->IdName.c_str());
    if(!chbody)
      fun::Run_ExceptioonFun(fun::PrintStr("The Chrono body \'%s\' is missing.",body->IdName.c_str()));
    types[cb]=unsigned(body->Type);
    mkbounds[cb]=unsigned(body->MkBound);
    pos[cb]=TDouble3(chbody->GetPos().x(),chbody->GetPos().y(),chbody->GetPos().z());
    const ChQuaterniond q=chbody->GetRot();
    rot[cb*4+0]=q.e0();
    rot[cb*4+1]=q.e1();
    rot[cb*4+2]=q.e2();
    rot[cb*4+3]=q.e3();
    vel[cb]=TDouble3(chbody->GetPosDt().x(),chbody->GetPosDt().y(),chbody->GetPosDt().z());
    omega[cb]=TDouble3(chbody->GetAngVelParent().x(),chbody->GetAngVelParent().y(),chbody->GetAngVelParent().z());
  }
}

//==============================================================================
/// Restores Chrono rigid body state for DualSPHysics restart.
//==============================================================================
void DsChronoCpuBase::SetRestartState(double chtime,unsigned bodycount
  ,const unsigned* types,const unsigned* mkbounds,const tdouble3* pos
  ,const double* rot,const tdouble3* vel,const tdouble3* omega)
{
  if(bodycount!=ChData.GetBodyCount())
    fun::Run_ExceptioonFun("Chrono restart body count does not match the XML configuration.");
  MphysicalSystem->SetChTime(chtime);
  for(unsigned cb=0;cb<bodycount;cb++){
    const JChBody* body=ChData.GetBody(cb);
    if(types[cb]!=unsigned(body->Type) || mkbounds[cb]!=unsigned(body->MkBound))
      fun::Run_ExceptioonFun(fun::PrintStr("Chrono restart body %u does not match the XML configuration.",cb));
    if(body->GetUseFea()) continue;
    auto chbody=MphysicalSystem->SearchBody(body->IdName.c_str());
    if(!chbody)
      fun::Run_ExceptioonFun(fun::PrintStr("The Chrono body \'%s\' is missing.",body->IdName.c_str()));
    chbody->SetPos(ChVector3d(pos[cb].x,pos[cb].y,pos[cb].z));
    chbody->SetRot(ChQuaterniond(rot[cb*4+0],rot[cb*4+1],rot[cb*4+2],rot[cb*4+3]));
    chbody->SetPosDt(ChVector3d(vel[cb].x,vel[cb].y,vel[cb].z));
    chbody->SetAngVelParent(ChVector3d(omega[cb].x,omega[cb].y,omega[cb].z));
    chbody->EmptyAccumulator(0);
  }
  RunState=RSTATE_Results;
}

//<vs_chronofea_ini>
//==============================================================================
/// Saves Chrono FEA node state for DualSPHysics restart.
//==============================================================================
void DsChronoCpuBase::GetRestartStateFea(unsigned feanodecount,unsigned* fearefs
  ,tdouble3* feapos,double* fearot,tdouble3* feavel,tdouble3* feaomega,tdouble3* feaacc
  ,tdouble3* fearotacc)const{
#ifndef DISABLE_CHRONO_FEA
  if(UseFea && FeaBeamsObj)
    FeaBeamsObj->GetRestartState(feanodecount,fearefs,feapos,fearot
                                 ,feavel,feaomega,feaacc,fearotacc);
#endif
}

//==============================================================================
/// Restores Chrono FEA node state for DualSPHysics restart.
//==============================================================================
void DsChronoCpuBase::SetRestartStateFea(unsigned feanodecount,const unsigned* fearefs
  ,const tdouble3* feapos,const double* fearot,const tdouble3* feavel,const tdouble3* feaomega
  ,const tdouble3* feaacc,const tdouble3* fearotacc){
#ifndef DISABLE_CHRONO_FEA
  if(UseFea && FeaBeamsObj)
    FeaBeamsObj->SetRestartState(feanodecount,fearefs,feapos,fearot
                                 ,feavel,feaomega,feaacc,fearotacc);
#endif
}

//==============================================================================
/// Returns the total number of FEA beam nodes stored by Chrono.
//==============================================================================
unsigned DsChronoCpuBase::GetFeaNodeCount()const{
#ifndef DISABLE_CHRONO_FEA
  return(UseFea && FeaBeamsObj? FeaBeamsObj->GetNodeCount(): 0);
#else
  return(0);
#endif
}
//<vs_chronofea_end>

//-------------------------------------------------------------------------------------
/// ----------------------------DsChronoCpuSingle--------------------------------------
//-------------------------------------------------------------------------------------

//==============================================================================
/// Constructor.
//==============================================================================
DsChronoCpuSingle::DsChronoCpuSingle(const JChronoData &chdata)
  :DsChronoCpuBase(chdata,(chdata.GetContactMethod()==JChronoData::SMC?
    static_cast<ChSystem*>(new ChSystemSMC):
    static_cast<ChSystem*>(new ChSystemNSC)),false){
}

//==============================================================================
/// Destructor.
//==============================================================================
DsChronoCpuSingle::~DsChronoCpuSingle(){
}
