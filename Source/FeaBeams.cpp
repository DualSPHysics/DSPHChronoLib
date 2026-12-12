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

/// \file FeaBeam.cpp \brief Implements the class \ref FeaBeam.

//<vs_chronofea_ini>
#include "FeaBeams.h"

#ifndef DISABLE_CHRONO_FEA
#include <float.h>
#include "FunDSPHChrono.h"

//-------- FEA dependencies ---------
#include "chrono/fea/ChBuilderBeam.h"
#include "chrono/fea/ChNodeFEAxyzrot.h"
#include "chrono/fea/ChMesh.h"
#include "chrono/physics/ChLoadContainer.h"
#include "chrono/fea/ChLoadsBeam.h"
#include "chrono/geometry/ChLineBSpline.h"


//-Use the namespace of Chrono.
using namespace ::chrono;
using namespace ::chrono::fea;


//-The allowed directions.
//-Las direcciones permitidas.
const tdouble3 DirX=TDouble3(1,0,0);
const tdouble3 DirY=TDouble3(0,1,0);
const tdouble3 DirZ=TDouble3(0,0,1);

//==============================================================================
/// Linearly interpolates a float3 value.
//==============================================================================
inline tfloat3 InterpFloat3(const tfloat3& a,const tfloat3& b,const double f){
  const float ff=float(f);
  return TFloat3(a.x+(b.x-a.x)*ff,a.y+(b.y-a.y)*ff,a.z+(b.z-a.z)*ff);
}

//##############################################################################
//# FeaBeams
//##############################################################################
/// \brief Manages a set of FeaBeam objects

//==============================================================================
/// Constructor
//==============================================================================
FeaBeams::FeaBeams()
  :ClassName("FeaBeams"){
  Reset();
  GbMesh=std::make_shared<ChMesh>();
  GbMesh->SetName(ClassName);
}

//==============================================================================
/// Destructor
//==============================================================================
FeaBeams::~FeaBeams(){
  for(unsigned b=0;b<BeamCount;b++)delete FeaBeamList[b];
  GbMesh.reset();
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void FeaBeams::Reset(){
  FeaBeamList.clear();
  FeaEndNodeList.clear();
  BeamCount=0;
  NodeCount=0;
  GbMesh.reset();
}

//==============================================================================
/// Returns a FeaBeam by index
//==============================================================================
FeaBeam* FeaBeams::GetFeaBeam(const unsigned n){
  FeaBeam *b=NULL;
  if(n>=BeamCount) fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",BeamCount-1,n));
  b=FeaBeamList[n];
  if(b==NULL)fun::Run_ExceptioonFun(fun::PrintStr("Builder %d is missing.",n));
  return(b);
}

//==============================================================================
/// Returns a FeaBeam by IdName
//==============================================================================
FeaBeam* FeaBeams::GetFeaBeam(const std::string name){
  FeaBeam *b=NULL;
  for(unsigned n=0;n<BeamCount;n++){
    FeaBeam *candidate=FeaBeamList[n];
    if(candidate && candidate->GetIdName()==name){
      b=candidate;
      break;
    }
  }
  if(!b)fun::Run_ExceptioonFun(fun::PrintStr("FeaBeam \"%s\" is missing.",name.c_str()));

  return(b);
}

//==============================================================================
/// Create the Fea Nodes in Chrono 
//==============================================================================
void FeaBeams::ConfigNodes(const JChronoData &chdata){
  for(unsigned cn=0;cn<chdata.GetNodeCount();cn++){
    const JChNodeFea *node=chdata.GetNode(cn);
    auto chnode=std::make_shared<ChNodeFEAxyzrot>(chrono::ChFrame<>(fdsch::Real3ToChVec(node->GetPos())));
    chnode->SetMass (node->GetMass());
    chnode->SetFixed(node->GetFixed());
    chnode->SetRef  (node->GetRef());
    //-Initial Conditions
    //-Apply initial velocities
    const tfloat3 vlinini=node->GetLinearVelini();
    const tfloat3 vangini=node->GetAngularVelini();
    if(vlinini!=TFloat3(0) || vangini!=TFloat3(0)){
      //-Apply initial linear velocity
      if(vlinini!=TFloat3(0))chnode->SetPosDt  (fdsch::Real3ToChVec(vlinini));
      //-Apply initial angular velocity
      if(vangini!=TFloat3(0))chnode->SetAngVelParent(fdsch::Real3ToChVec(vangini));
    }
    FeaEndNodeList.push_back(chnode);
    GbMesh->AddNode(chnode);
  }
}

//==============================================================================
/// Adds a new Builder to the vector
//==============================================================================
void FeaBeams::AddFeaBeam(JChBodyFea* body,bool simulate2d,const double dp){
  if(body){
    const std::string tx=fun::PrintStr("%s element is not allowed yet.",body->TypeFeaToStr().c_str());
    switch(body->GetTypeFea())  {
      case JChBodyFea::TpBodyFea::BeamEuler: AddBeamEuler(body,simulate2d,dp); break;
      default: fun::Run_ExceptioonFun("BodyFea type not allowed.");                   break;
    }
  }else fun::Run_ExceptioonFun("The FEA body is missing.");
}

//==============================================================================
/// Adds a new BeamEuler to the vector
//==============================================================================
void FeaBeams::AddBeamEuler(JChBodyFea* body,bool simulate2d,const double dp){
  BeamEuler *feabeam=NULL;
  feabeam=new BeamEuler(body,simulate2d,dp,FeaEndNodeList,GbMesh);
  if(!feabeam)fun::Run_ExceptioonFun("Cannot add a null object of BeamIga.");
  FeaBeamList.push_back(feabeam);
  BeamCount=(unsigned)FeaBeamList.size();
  NodeCount=0;
  for(unsigned b=0;b<BeamCount;b++)if(FeaBeamList[b])NodeCount+=FeaBeamList[b]->GetNodeCount();
}

//==============================================================================
/// Gets the restart state for all FEA nodes
//==============================================================================
void FeaBeams::GetRestartState(unsigned feanodecount,unsigned* fearefs
  ,tdouble3* feapos,double* fearot,tdouble3* feavel,tdouble3* feaomega
  ,tdouble3* feaacc,tdouble3* fearotacc)const{
  if(feanodecount!=NodeCount) fun::Run_ExceptioonFun("FEA node count does not match in GetRestartState.");
  unsigned cnode=0;
  for(unsigned b=0;b<BeamCount;b++){
    const FeaBeam* beam=FeaBeamList[b];
    if(!beam)fun::Run_ExceptioonFun("FEA beam is missing in GetRestartState.");
    const std::vector<std::shared_ptr<ChNodeFEAxyzrot>>& nodes=beam->GetNodes();
    for(unsigned n=0;n<unsigned(nodes.size());n++,cnode++){
      auto node=nodes[n];
      if(!node)fun::Run_ExceptioonFun("FEA node is missing in GetRestartState.");
      fearefs[cnode]=node->GetRef();
      feapos[cnode]=TDouble3(node->GetPos().x(),node->GetPos().y(),node->GetPos().z());
      fearot[cnode*4+0]=node->GetRot().e0();
      fearot[cnode*4+1]=node->GetRot().e1();
      fearot[cnode*4+2]=node->GetRot().e2();
      fearot[cnode*4+3]=node->GetRot().e3();
      feavel[cnode]=TDouble3(node->GetPosDt().x(),node->GetPosDt().y(),node->GetPosDt().z());
      feaomega[cnode]=TDouble3(node->GetAngVelParent().x(),node->GetAngVelParent().y(),node->GetAngVelParent().z());
      feaacc[cnode]=TDouble3(node->GetPosDt2().x(),node->GetPosDt2().y(),node->GetPosDt2().z());
      fearotacc[cnode]=TDouble3(node->GetAngAccParent().x(),node->GetAngAccParent().y(),node->GetAngAccParent().z());
    }
  }
}

//==============================================================================
/// Sets the restart state for all FEA nodes
//==============================================================================
void FeaBeams::SetRestartState(unsigned feanodecount,const unsigned* fearefs
  ,const tdouble3* feapos,const double* fearot,const tdouble3* feavel
  ,const tdouble3* feaomega,const tdouble3* feaacc,const tdouble3* fearotacc){
  if(feanodecount!=NodeCount) fun::Run_ExceptioonFun("FEA node count does not match in SetRestartState.");
  unsigned cnode=0;
  for(unsigned b=0;b<BeamCount;b++){
    FeaBeam* beam=FeaBeamList[b];
    if(!beam)fun::Run_ExceptioonFun("FEA beam is missing in SetRestartState.");
    const std::vector<std::shared_ptr<ChNodeFEAxyzrot>>& nodes=beam->GetNodes();
    for(unsigned n=0;n<unsigned(nodes.size());n++,cnode++){
      auto node=nodes[n];
      if(!node)fun::Run_ExceptioonFun("FEA node is missing in SetRestartState.");
      //-Check if refs match to ensure consistency
      if(fearefs[cnode]!=node->GetRef()) fun::Run_ExceptioonFun("FEA node references do not match in SetRestartState.");
      node->SetPos(fdsch::Real3ToChVec(feapos[cnode]));
      chrono::ChQuaternion<> qrot(fearot[cnode*4+0],fearot[cnode*4+1],fearot[cnode*4+2],fearot[cnode*4+3]);
      node->SetRot(qrot);
      node->SetPosDt(fdsch::Real3ToChVec(feavel[cnode]));
      node->SetAngVelParent(fdsch::Real3ToChVec(feaomega[cnode]));
      node->SetPosDt2(fdsch::Real3ToChVec(feaacc[cnode]));
      node->SetAngAccParent(fdsch::Real3ToChVec(fearotacc[cnode]));
    }
    beam->TransferData(0);
  }
}

//##############################################################################
//# FeaBeam
//##############################################################################
/// \brief Manages the info of Finite Elements between DualSPHysics and Chrono.

//==============================================================================
/// Constructor.
//==============================================================================
FeaBeam::FeaBeam(JChBodyFea* bodyFea,TpFeaBeam tpfeabeam,bool simulate2d,const double dp)
  :FeaBeamType(tpfeabeam),ClassName("FeaBeam"),Simulate2D(simulate2d),Dp(dp)
{
  Reset();
  NodeCount=bodyFea->GetNodeCount();
  BodyFea=bodyFea;
}

//==============================================================================
/// Destructor.
//==============================================================================
FeaBeam::~FeaBeam()
{
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void FeaBeam::Reset(){
  NodeCount=0;
  SegCount=0;
  BodyFea=NULL;
  LoadContainer=NULL;
  Yref=PointR=0.0;
  PointA=PointB=TDouble3(DBL_MAX);
  PointAFixed=PointBFixed=false;
  //Located=false;
  UseLinLoads=false;
  PointR=0;
}

//==============================================================================
/// Checks the number of nodes are equals in DSPH and in Chrono
//==============================================================================
void FeaBeam::CheckDataSize(){
  const std::string msg1="The number of nodes used by ";
  const std::string msg2=fun::PrintStr("are different from the number of nodes of the current FeaBeam. (BodyFea: %s).",BodyFea->IdName.c_str());

  const unsigned chnodecount=NodeCount;
  if(NodeCount!=(unsigned)BodyFea->GetNodeCount())fun::Run_ExceptioonFun(fun::PrintStr("%s DualSPHysics %s",msg1.c_str(),msg2.c_str()));
  if(NodeCount!=(unsigned)chnodecount)						fun::Run_ExceptioonFun(fun::PrintStr("%s Chrono %s",msg1.c_str(),msg2.c_str()));
}

//==============================================================================
/// Stores the width and tickness of the rectangular beam in function the 
/// direction in global coordinates.
//==============================================================================
void FeaBeam::GetBeamSize(const tdouble3 dir,const tdouble3 size,double &wy,double &wz){
  const tdouble3 p1=PointA;
  const tdouble3 p2=PointB;
  const bool built=false;
  //- X-direction
  if(fun::IsEqual(dir,DirX,DBL_EPSILON)){
    const double dx=std::abs(p1.x-p2.x);
    if(size.x && !fun::IsEqual(dx,size.x,DBL_EPSILON) && built)
      fun::Run_ExceptioonFun(
        fun::PrintStr("The distance between PointA.X and PointB.X should be equal than Size.X for beams in X-Direction"));
    wy=size.y;
    wz=size.z;
  }
  //- Y-direction
  else if(fun::IsEqual(dir,DirY,DBL_EPSILON)){
    const double dy=std::abs(p1.y-p2.y);
    if(size.y && !fun::IsEqual(dy,size.y,DBL_EPSILON) && built)
      fun::Run_ExceptioonFun(
        fun::PrintStr("The distance between PointA.Y and PointB.Y should be equal than Size.Y for beams in Y-Direction"));
    wy=size.x;
    wz=size.z;
  }
  //- Z-direction
  else if(fun::IsEqual(dir,DirZ,DBL_EPSILON)) {
    const double dz=std::abs(p1.z-p2.z);
    if(size.z && !fun::IsEqual(dz,size.z,DBL_EPSILON) && built)
      fun::Run_ExceptioonFun(
        fun::PrintStr("The distance between PointA.Z and PointB.Z should be equal than Size.Z for beams in Z-Direction"));
    wy=size.x;
    wz=size.y;
  }
  else fun::Run_ExceptioonFun(
    fun::PrintStr("Only the vector directions (1,0,0), (0,1,0) and (0,0,1) are allowed yet."));
}

//==============================================================================
/// Stores the width and tickness of the rectangular beam in function the 
/// direction fom local to global coordinates.
//==============================================================================
void FeaBeam::GetGlobalBeamSize(const tdouble3 dir,const tdouble3 size,double &wy,double &wz){
  const tdouble3 p1=PointA;
  const tdouble3 p2=PointB;
  const bool built=false;
  //- X-direction
  if(fun::IsEqual(dir,DirX,DBL_EPSILON)){
    const double dx=std::abs(p1.x-p2.x);
    if(size.x && !fun::IsEqual(dx,size.x,DBL_EPSILON) && built)
      fun::Run_ExceptioonFun(fun::PrintStr("The distance between PointA.X and PointB.X should be equal than Size.X for beams in X-Direction"));
    wy=size.y;
    wz=size.z;
  }
  //- Other directions
  else{
    //-Rotate local dimensions to align with the global coordinate system
    wy=abs(size.y*dir.y)+abs(size.z*dir.z);
    wz=abs(size.z*dir.y)+abs(size.y*dir.z);
  }
}


//==============================================================================
/// Transfers forces from DSPH to Chrono
//==============================================================================
void FeaBeam::TransferForces(const tfloat3 fcoef){
  if(!BodyFea->GetFixed()){
    CheckDataSize();
    if (UseLinLoads)LinearLoads (fcoef);
    else            ForceOnNodes(fcoef);
    if(!Simulate2D) TorqueOnNodes(fcoef);
    BodyFea->ResetForce ();
    BodyFea->ResetTorque();
    BodyFea->ResetVel   ();
    BodyFea->ResetAce   ();
    BodyFea->ResetLoad  ();
  }
}

//==============================================================================
///Transfers node positions from Chrono to DSPH
//==============================================================================
void FeaBeam::TransferData(double dt){
  CheckDataSize();
  //-Temporal arrays
  tdouble3* pos=nullptr,*force=nullptr, *torq=nullptr,*vel=nullptr,*ace=nullptr;
  tdouble4* rot=nullptr;
  try{
    pos  =new tdouble3[NodeCount]; //-Store positions
    force=new tdouble3[NodeCount]; //-Store forces
    torq =new tdouble3[NodeCount]; //-Store torques
    vel  =new tdouble3[NodeCount]; //-Store velocities
    ace  =new tdouble3[NodeCount]; //-Store accelerations
    rot  =new tdouble4[NodeCount]; //-Store rotations
  }
  catch(const std::bad_alloc){ fun::Run_ExceptioonFun(fun::PrintStr("Could not allocate the requested memory.")); }


  //-Transfers the force DSPH->Chrono
  for(unsigned n=0;n<NodeCount;n++){
    auto node=std::shared_ptr<ChNodeFEAxyzrot>(NodeList[n]); ///<The current node
    //-Get data from Chrono
    tdouble3 posn  =TDouble3(node->GetPos().x(),Simulate2D?Yref:node->GetPos().y(),node->GetPos().z()); //-Get node position
    tdouble3 veln  =TDouble3(node->GetPosDt().x(),Simulate2D?0:node->GetPosDt().y(),node->GetPosDt().z()); //-Get node velocity
    tdouble3 acen  =TDouble3(node->GetPosDt2().x(),Simulate2D?0:node->GetPosDt2().y(),node->GetPosDt2().z()); //-Get node acceleration
    tdouble3 forcen=TDouble3(node->GetForce().x(),Simulate2D?0:node->GetForce().y(),node->GetForce().z()); //-Get node force
    tdouble3 torqn =TDouble3(node->GetTorque().x(),Simulate2D?0:node->GetTorque().y(),node->GetTorque().z()); //-Get node torque
    tdouble3 velann=TDouble3(Simulate2D?0:node->GetAngVelParent().x(),node->GetAngVelParent().y(),Simulate2D?0:node->GetAngVelParent().z()); //-Get node angular velocity
    const auto qrot=node->GetRot();
    tdouble4 rotn=TDouble4(qrot.e0(),qrot.e1(),qrot.e2(),qrot.e3()); //-Get node rotation
    //tdouble3 disn  =dt>0.0?TDouble3(veln.x*dt,veln.y*dt,veln.z*dt):TDouble3(0); //-Calculates the displacement
    //-Store data
    if(pos && force && vel && ace && rot){
      pos  [n]=posn;
      force[n]=forcen;
      torq [n]=torqn;
      vel  [n]=veln;
      ace  [n]=acen;
      rot  [n]=rotn;
    }
    else fun::Run_ExceptioonFun(fun::PrintStr("Could not allocate the requested memory for the arrays of %d nodes.", NodeCount));

    //-Overwrite node data to avoid Y-Movement for 2D-Simulations
    node->SetPos         (fdsch::Real3ToChVec(posn));
    node->SetPosDt       (fdsch::Real3ToChVec(veln));
    node->SetPosDt2      (fdsch::Real3ToChVec(acen));
    node->SetForce       (fdsch::Real3ToChVec(forcen));
    node->SetTorque      (fdsch::Real3ToChVec(torqn));
    node->SetAngVelParent(fdsch::Real3ToChVec(velann)); //-Not store for SPH. It is only written back in Chrono to avoid movements at X and Z in 2D.
  }

  //-Check for Not-A-Number values
  //-Comprueba que no haya valores no numericos.
  if(fdsch::CheckForNaNs(pos,NodeCount))
    fun::Run_ExceptioonFun(fun::PrintStr("Some node position is a Not-A-Number value \'%s\'. It could happen because the forces are very high for the elasticity parameters of the body.",BodyFea->IdName.c_str()));

  //-Write data to FEA body
  BodyFea->UpdatePos   (pos);
  BodyFea->UpdateForce (force);
  BodyFea->UpdateTorque(torq);
  BodyFea->UpdateVel   (vel);
  BodyFea->UpdateAce   (ace);
  BodyFea->UpdateRot   (rot);

  //-Deletes temporal lists
  delete[] pos;   pos=NULL;
  delete[] force; force=NULL;
  delete[] torq;  torq=NULL;
  delete[] vel;   vel=NULL;
  delete[] ace;   ace=NULL;
  delete[] rot;   rot=NULL;

  //-Transfer loads to DSPH
  if(UseLinLoads){
    tdouble3 *load=nullptr;
    try{
      load=new tdouble3[SegCount]; //-Store loads
    }
    catch(const std::bad_alloc){ fun::Run_ExceptioonFun(fun::PrintStr("Could not allocate the requested memory.")); }

    for(unsigned n=0;n<SegCount;n++){
      auto chload=std::shared_ptr<ChLoadBeamWrenchDistributed>(LoadList[n]);
      ChVector3d chloadb=chload->GetLoader()->GetForcePerUnit();
      tdouble3 loadb=TDouble3(chloadb.x(),Simulate2D?0:chloadb.y(),chloadb.z()); //-Get beam load
      //-Store data
      if(load)load[n]=loadb;
      else fun::Run_ExceptioonFun(fun::PrintStr("Could not allocate the requested memory for the arrays of %d nodes.",NodeCount));
      chload->GetLoader()->SetForcePerUnit(fdsch::Real3ToChVec(loadb));
    }
    BodyFea->UpdateLoad(load);
    delete[] load;  load=NULL;
  }
}

//==============================================================================
/// Transfers linear forces on nodes from DSPH to Chrono
//==============================================================================
void FeaBeam::ForceOnNodes(const tfloat3 fcoef) {
  const tdouble3 *forcein=BodyFea->GetForceArray();  ///<Forces to apply from DualSPHysics
  //-Loop to set the force of each node
  for(unsigned n=0;n<NodeCount;n++){
    tdouble3 forc=forcein[n]; ///<The current force value
    tfloat3 torq=TFloat3(0);  ///<The current torsional force value
    //if(!Simulate2D) torque=torquein[n]; ///<The current torsional force value
    ChVector3d chforce=fdsch::Real3ToChVec(forc);
    //-Multiplies the force by the coefficient introduced by user.
    if(fcoef!=TFloat3(FLT_MAX))chforce=ChVector3d(chforce.x()*fcoef.x,chforce.y()*fcoef.y,chforce.z()*fcoef.z);
    auto node=std::shared_ptr<ChNodeFEAxyzrot>(NodeList[n]); ///<The current node
    node->SetForce(chforce);
    node->SetTorque(fdsch::Real3ToChVec(torq));
  }
}

//==============================================================================
/// Transfers linear loads along beam by using a container from DSPH to Chrono
//==============================================================================
void FeaBeam::LinearLoads(const tfloat3 fcoef){
  const tdouble3 *loadin=BodyFea->GetLoadArray();  ///<Loads to apply from DualSPHysics
  //-Loop to set the linear load of each beam
  for(unsigned n=0;n<SegCount;n++){
    tdouble3 forc=loadin[n]; ///<The current force value
    tfloat3 torq=TFloat3(0);  ///<The current torsional force value
    ChVector3d chforce=fdsch::Real3ToChVec(forc);
    //-Multiplies the force by the coefficient introduced by user.
    if(fcoef!=TFloat3(FLT_MAX))chforce=ChVector3d(chforce.x()*fcoef.x,chforce.y()*fcoef.y,chforce.z()*fcoef.z);
    auto chload=std::shared_ptr<ChLoadBeamWrenchDistributed>(LoadList[n]);
    chload->GetLoader()->SetForcePerUnit(chforce);
  }
}

//==============================================================================
/// Transfers torques on nodes from DSPH to Chrono
//==============================================================================
void FeaBeam::TorqueOnNodes(const tfloat3 tcoef){
  const tdouble3 *torqin=BodyFea->GetTorqueArray();  ///<Torques to apply from DualSPHysics
  //-Loop to set the torque of each node
  for(unsigned n=0;n<NodeCount;n++){
    tdouble3 torq=torqin[n]; ///<The current torque value
    ChVector3d chtorq=fdsch::Real3ToChVec(torq);
    //-Multiplies the torque by the coefficient introduced by user.
    if(tcoef!=TFloat3(FLT_MAX))chtorq=ChVector3d(chtorq.x()*tcoef.x,chtorq.y()*tcoef.y,chtorq.z()*tcoef.z);
    auto node=std::shared_ptr<ChNodeFEAxyzrot>(NodeList[n]); ///<The current node
    node->SetTorque(chtorq);
  }
}

//==============================================================================
///Checks the displacement of each node. Returns true if it reaches the max value.
//==============================================================================
bool FeaBeam::CheckDisplacement(const double max,const double dt){
  bool err=false;
  CheckDataSize();
  //-Transfers the force DSPH->Chrono
  for(unsigned n=0;n<NodeCount&&!err;n++){
    auto node=std::shared_ptr<ChNodeFEAxyzrot>(NodeList[n]); ///<The current node
    //-Get data from Chrono
    const tdouble3 vel=fdsch::ChVecToDouble3(node->GetPosDt());
    double dx=vel.x*dt;
    double dy=vel.y*dt;
    double dz=vel.z*dt;
    if(dx>max||dy>max||dz>max)err=true;
  }
  return (err);
}

//==============================================================================
/// Create FEA nodes
//==============================================================================
void FeaBeam::CreateNodes(const unsigned build,const tdouble3 dir
  ,const std::shared_ptr<ChMesh> gbmesh){
  NodeCount=BodyFea->GetNodeCount();
  NodeList.clear(); 
  NodeList.resize(NodeCount);
  
  ChMatrix33<> rot;
  rot.SetFromAxisX(fdsch::Real3ToChVec(PointB)-fdsch::Real3ToChVec(PointA),fdsch::Real3ToChVec(dir));
    
  for(unsigned n=1;n<NodeCount-1;n++){
    const tdouble3 pos=(dir*Dp*n)+PointA;
    auto node=std::make_shared<ChNodeFEAxyzrot>(ChFrame<>(fdsch::Real3ToChVec(pos),rot));
    //-Add nodes
    NodeList[n]=node;
    gbmesh->AddNode(node);
  }
}

//==============================================================================
/// Adds the initial velocity.
//==============================================================================
void FeaBeam::ApplyInitialVel(){
  //-Loads initial velocities
  const tfloat3 vlinini=BodyFea->GetLinearVelini();
  const tfloat3 vangini=BodyFea->GetAngularVelini();
  const tfloat3 nodeAvlin=BodyFea->GetNodeA().GetLinearVelini();
  const tfloat3 nodeBvlin=BodyFea->GetNodeB().GetLinearVelini();
  const tfloat3 nodeAvang=BodyFea->GetNodeA().GetAngularVelini();
  const tfloat3 nodeBvang=BodyFea->GetNodeB().GetAngularVelini();
  const bool useBodyLin=(vlinini!=TFloat3(0));
  const bool useBodyAng=(vangini!=TFloat3(0));
  const bool useNodeLin=(nodeAvlin!=TFloat3(0) || nodeBvlin!=TFloat3(0));
  const bool useNodeAng=(nodeAvang!=TFloat3(0) || nodeBvang!=TFloat3(0));

  //-Apply initial velocities
  if(useBodyLin || useBodyAng || useNodeLin || useNodeAng){
    //-Transfers the initial velocities DSPH->Chrono
    for(unsigned n=0;n<NodeCount;n++){
      auto node=std::shared_ptr<ChNodeFEAxyzrot>(NodeList[n]); ///<The current node
      const double f=(NodeCount>1? double(n)/double(NodeCount-1): 0.);
      const tfloat3 vlin=(useBodyLin? vlinini: (useNodeLin? InterpFloat3(nodeAvlin,nodeBvlin,f): TFloat3(0)));
      const tfloat3 vang=(useBodyAng? vangini: (useNodeAng? InterpFloat3(nodeAvang,nodeBvang,f): TFloat3(0)));
      if(vlin!=TFloat3(0))node->SetPosDt(fdsch::Real3ToChVec(vlin));
      if(vang!=TFloat3(0))node->SetAngVelParent(fdsch::Real3ToChVec(vang));
    }
  }
}

//==============================================================================
/// Sort node list. 
//==============================================================================
//void FeaBeam::SortNodes(const tdouble3 dir){
//  //tdouble3 fn=fdsch::ChVecToDouble3(NodeList.front()->GetPos()); //-First node position
//  //tdouble3 ln=fdsch::ChVecToDouble3(NodeList.back() ->GetPos()); //-Last node position
//  //if((PointAFixed && ln==PointA) || (PointBFixed && ln==PointB))std::reverse(std::begin(NodeList),std::end(NodeList));
//  tdouble3 fn=fdsch::ChVecToDouble3(NodeList.front()->GetPos())*dir; //-First node position
//  tdouble3 ln=fdsch::ChVecToDouble3(NodeList.back() ->GetPos())*dir; //-Last node position
//  if(fun::IsGtEqual(fn,ln,DBL_EPSILON))std::reverse(std::begin(NodeList),std::end(NodeList));
//}

//##############################################################################
//# BeamEuler
//##############################################################################
/// \brief Manages the info of Finite Elements type Euler between DualSPHysics and Chrono.
//==============================================================================
/// Constructor.
//==============================================================================
BeamEuler::BeamEuler(JChBodyFea* bodyFea,bool simulate2d,const double dp
  ,std::vector<std::shared_ptr<ChNodeFEAxyzrot>> feanodelist
  ,std::shared_ptr<chrono::fea::ChMesh> gbmesh)
  :FeaBeam(bodyFea,TpFeaBeam::Euler,simulate2d,dp)
{
  Config(feanodelist,gbmesh);
}

//==============================================================================
/// Destructor.
//==============================================================================
BeamEuler::~BeamEuler(){
  LoadContainer.reset();
  BeamList.clear();
  NodeList.clear();
  LoadList.clear();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void BeamEuler::Reset(){
  ChronoBuilder.reset();
  LoadContainer.reset();
}

//==============================================================================
/// Configures the Builder Euler
//==============================================================================
void BeamEuler::Config(std::vector<std::shared_ptr<ChNodeFEAxyzrot>> feanodelist
                       ,std::shared_ptr<chrono::fea::ChMesh> gbmesh){
  JChBeamEuler *beam=(JChBeamEuler*)BodyFea;
  if(!beam) fun::Run_ExceptioonFun("Cannot configure a null BodyFea.");
  //const double mass=BodyFea->GetMass();
  const JChBodyFea::TpBuild build=BodyFea->GetBuild();
    
  //-Get allowed collision overlap
  //const JChBodyFea::TpCollisionFea cmode=BodyFea->GetCollisionMode();
  const double coverlap=BodyFea->GetCollisionOverlap();
  PointR=coverlap;

  //-Read Data from DSPH
  PointA=beam->GetPointA();
  PointB=beam->GetPointB();
  const JChNodeFea nodeA=beam->GetNodeA();
  const JChNodeFea nodeB=beam->GetNodeB();
  const unsigned refA=nodeA.GetRef();
  const unsigned refB=nodeB.GetRef();
  PointAFixed=nodeA.GetFixed();
  PointBFixed=nodeB.GetFixed();
  UseLinLoads=BodyFea->GetUseLinLoads();

  //-Build nodes
  auto chnodeA=fdsch::GetFeaNodeByRef(refA,gbmesh->GetNodes());
  auto chnodeB=fdsch::GetFeaNodeByRef(refB,gbmesh->GetNodes());
  //-Chech for nulls
  if(!chnodeA)fun::Run_ExceptioonFun(fun::PrintStr("FeaNode ref=%d does not exist.",refA));  
  if(!chnodeB)fun::Run_ExceptioonFun(fun::PrintStr("FeaNode ref=%d does not exist.",refB));  
  //-Apply constraints
  chnodeA->SetFixed(PointAFixed);
  chnodeB->SetFixed(PointBFixed);
  //-Main points and direction of the beam
  ChVector3d pointA(fdsch::Real3ToChVec(PointA));
  ChVector3d pointB(fdsch::Real3ToChVec(PointB));
  const tdouble3 dir=fdsch::VecUnitary(PointB-PointA); //-Vector of direction normalized. | Vector de direccion normalizado.
  ChVector3d direction(fdsch::Real3ToChVec(dir));

  //-Store the Y reference for 2D simulations
  if(Simulate2D){
    if(PointA.y==PointB.y)      Yref=PointA.y;
    else if(beam->GetBuild()<3) fun::Run_ExceptioonFun(fun::PrintStr("Y-Position of PointA and PointB should be the same for 2D-Simulations %d."));
  }
  //-Sets the section and configures the elasticity and damping
  /**
  * Create a section, with elasticity and damping property.
  * Euler beams require ChBeamSectionEuler.
  */
  const JChBeamEuler::StSectionAdv sec=*beam->GetSection();
  const double diameter=sec.Radius*2;
  //-Configures the section
  std::shared_ptr<ChBeamSectionEulerAdvanced> section=std::make_shared<ChBeamSectionEulerAdvanced>(); //-The pointer to section
  if(beam->GetShape()==JChBodyFea::TpShape::Circular) {
    section->SetAsCircularSection(diameter);
    section->SetCircular(true);
    if(!coverlap)PointR=sec.Radius; //Set the radius as the allowed ditance to overlap
  }
  else {
    double wy=0.0;
    double wz=0.0;
    //double wy=sec.Size.y; double wz=sec.Size.z; //<Size.y is the Z-axis in Chrono; Size.z is the Y-axis in Chrono
    GetGlobalBeamSize(dir,sec.Size,wy,wz);
    section->SetAsRectangularSection(wy,wz);
    section->SetCircular(false);
    //-Set the measures
    if(!coverlap)PointR=wy>=wz?wy/2.0:wz/2.0; //Set the biger side as the allowed ditance to overlap
  }

  //-Add properties to the section
  section->SetDensity(sec.Density);
  section->SetYoungModulus(sec.Young);
  section->SetShearModulus(sec.Ghear);
  section->SetRayleighDamping(sec.RaleyghDamping);
  //section->SetAxialRigidMul(sec.AxRigMul);

  //-Create and Build the beam
  if(build==JChBodyFea::TpBuild::Auto){ //-Auto
    //-Use the ChBuilderBeamEuler tool for creating a straight rod divided in Nel elements
    SegCount=beam->GetSegmentCount();
    BeamList.clear(); BeamList.resize(SegCount);
    ChronoBuilder=std::make_shared<ChBuilderBeamEuler>();
    ChronoBuilder->BuildBeam(gbmesh,section,SegCount,chnodeA,chnodeB,direction);
    //-Configures the nodes of the edges.
    //ChronoBuilder->GetLastBeamNodes().front()->SetFixed(PointAFixed);  //Set to fixed or not the first node
    //ChronoBuilder->GetLastBeamNodes().back() ->SetFixed(PointBFixed);  //Set to fixed or not the last node
    NodeList=ChronoBuilder->GetLastBeamNodes();
    BeamList=ChronoBuilder->GetLastBeamElements();
  }
  else if(build==JChBodyFea::TpBuild::Manual){
    CreateNodes(build,dir,gbmesh);
    const unsigned segcount=NodeCount-1;
    BeamList.clear();
    BeamList.reserve(segcount);
    SegCount=segcount;
    //-Add poinA and pointB
    NodeList[0       ]=chnodeA;
    NodeList[segcount]=chnodeB;
    for(unsigned e=0;e<segcount;e++){
      // Create an Euler-Bernoulli beam with a single element
      auto element=std::make_shared<ChElementBeamEuler>();
      element->SetNodes(NodeList[e],NodeList[e+1]);
      element->SetSection(section);
      gbmesh->AddElement(element);
      BeamList.push_back(element);
    }
    if(!SegCount)SegCount=(unsigned)BeamList.size();
  }

  //-Sort node list.
  //SortNodes(dir);

  //-Check node and segment number
  const unsigned chnodecount=(unsigned)NodeList.size();
  const unsigned chsegcount=(unsigned)BeamList.size();
  if(NodeCount!=chnodecount)fun::Run_ExceptioonFun(fun::PrintStr("The number of user-defined nodes are %d, but Chrono defined %d.",NodeCount,chnodecount));
  if(SegCount!=chsegcount)fun::Run_ExceptioonFun(fun::PrintStr("The number of user-defined segments are %d, but Chrono defined %d.",SegCount,chsegcount));
  if(!NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("The number of user-defined nodes is %d.",NodeCount));
  if(!SegCount)fun::Run_ExceptioonFun(fun::PrintStr("The number of user-defined nodes is %d.",SegCount));

  //-Calculate the mas of each node
  //const double massnode=mass>0?mass/chnodecount:0;
  //-Loop to store the information of the nodes created by chrono
  //if(massnode)for(unsigned n=0;n<NodeCount;n++)NodeList[n]->SetMass(massnode);

  //-Configures the container if this feabeam uses linear loads
  if(UseLinLoads){
    LoadContainer=std::make_shared<ChLoadContainer>();
    LoadContainer->SetName(gbmesh->GetName()+"_container");
    LoadList.clear(); LoadList.resize(SegCount);
    for(unsigned n=0;n<SegCount;n++){
      auto chbeam=BeamList[n];
      auto chload=std::make_shared<ChLoadBeamWrenchDistributed>(chbeam);
      LoadContainer->Add(chload);
      LoadList[n]=chload;
    }
  }

  //-Apply the initial conditions.
  ApplyInitialVel();

  //-Transfers the initial data to DSPH
  TransferData(0);
}
#endif // !DISABLE_CHRONO_FEA
//<vs_chronofea_end>
