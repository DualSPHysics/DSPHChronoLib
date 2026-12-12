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

/// \file JChronoData.cpp \brief Implements the class \ref JChronoData.

#include "JChronoData.h"
#include "Functions.h"
#include "FunDSPHChrono.h"
#include <algorithm>    // std::sort
#include <climits>

using std::string;

//##############################################################################
//# JChValues
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChValues::JChValues(){
  ClassName="JChValues";
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JChValues::~JChValues(){
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChValues::Reset(){
  LisValue.clear();
}

//==============================================================================
/// Returns data type in text.
//==============================================================================
std::string JChValues::TypeToStr(TpValue type){
  string tx="???";
  switch(type){
    case JChValues::TP_Text:     tx="text";     break;
    case JChValues::TP_Int:      tx="int";      break;
    case JChValues::TP_Uint:     tx="uint";     break;
    case JChValues::TP_Double:   tx="double";   break;
    case JChValues::TP_Int3:     tx="int3";     break;
    case JChValues::TP_Uint3:    tx="uint3";    break;
    case JChValues::TP_Double3:  tx="double3";  break;
  }
  return(tx);
}

//==============================================================================
/// Returns position in LisBody (UINT_MAX when it was not found).
//==============================================================================
unsigned JChValues::IndexByName(const std::string &name)const{
  unsigned ipos=0;
  for(;ipos<GetCount() && LisValue[ipos].name!=name;ipos++);
  return(ipos<GetCount()? ipos: UINT_MAX);
}

//==============================================================================
/// Returns value void.
//==============================================================================
JChValues::StValue JChValues::GetValueVoid(TpValue type,const std::string name)const{
  StValue va;
  va.type=type;
  va.name=name;
  va.vdouble3=TDouble3(0);
  return(va);
}

//==============================================================================
/// Add new value in LisValue.
//==============================================================================
void JChValues::AddValue(const StValue &va){
  if(IndexByName(va.name)!=UINT_MAX)Run_Exceptioon("Name is already in use for other Value.");
  LisValue.push_back(va);
}

//==============================================================================
/// Add value with type string.
//==============================================================================
void JChValues::AddValueStr(const std::string &name,std::string v){
  StValue va=GetValueVoid(TP_Text,name);
  va.vtext=v;
  AddValue(va);
}

//==============================================================================
/// Add value with type int.
//==============================================================================
void JChValues::AddValueInt(const std::string &name,int v){
  StValue va=GetValueVoid(TP_Int,name);
  va.vint=v;
  AddValue(va);
}

//==============================================================================
/// Add value with type unsigned.
//==============================================================================
void JChValues::AddValueUint(const std::string &name,unsigned v){
  StValue va=GetValueVoid(TP_Uint,name);
  va.vuint=v;
  AddValue(va);
}

//==============================================================================
/// Add value with type double.
//==============================================================================
void JChValues::AddValueDouble(const std::string &name,double v){
  StValue va=GetValueVoid(TP_Double,name);
  va.vdouble=v;
  AddValue(va);
}

//==============================================================================
/// Add value with type tint3.
//==============================================================================
void JChValues::AddValueInt3(const std::string &name,tint3 v){
  StValue va=GetValueVoid(TP_Int3,name);
  va.vint3=v;
  AddValue(va);
}

//==============================================================================
/// Add value with type tuint3.
//==============================================================================
void JChValues::AddValueUint3(const std::string &name,tuint3 v){
  StValue va=GetValueVoid(TP_Uint3,name);
  va.vuint3=v;
  AddValue(va);
}

//==============================================================================
/// Add value with type tdouble3.
//==============================================================================
void JChValues::AddValueDouble3(const std::string &name,tdouble3 v){
  StValue va=GetValueVoid(TP_Double3,name);
  va.vdouble3=v;
  AddValue(va);
}

//==============================================================================
/// Checks if the value and type exist.
//==============================================================================
bool JChValues::ExistsValue(const std::string &name,TpValue type)const{
  unsigned ipos=IndexByName(name);
  return(ipos!=UINT_MAX && LisValue[ipos].type==type);
}

//==============================================================================
/// Checks if the value and type exist.
//==============================================================================
bool JChValues::ExistsValue(const std::string &name)const{
  return(IndexByName(name)!=UINT_MAX);
}

//==============================================================================
/// Checks if the value exists and its type is valid. Returns index of value.
//==============================================================================
unsigned JChValues::CheckValueType(const std::string &name,TpValue type,bool optional)const{
  unsigned ipos=IndexByName(name);
  if(ipos==UINT_MAX && !optional)Run_Exceptioon(string("Value with name \'")+name+"\' not found.");
  if(ipos!=UINT_MAX && LisValue[ipos].type!=type)Run_Exceptioon(string("Type of value \'")+name+"\' does not match with type \'"+TypeToStr(type)+"\'.");
  return(ipos);
}

//==============================================================================
/// Returns value with type string.
//==============================================================================
std::string JChValues::GetValueStr(const std::string &name,bool optional,std::string v)const{
  unsigned ipos=CheckValueType(name,TP_Text,optional);
  return(ipos==UINT_MAX?v:LisValue[ipos].vtext);
}

//==============================================================================
/// Returns value with type int.
//==============================================================================
int JChValues::GetValueInt(const std::string &name,bool optional,int v)const{
  unsigned ipos=CheckValueType(name,TP_Int,optional);
  return(ipos==UINT_MAX?v:LisValue[ipos].vint);
}

//==============================================================================
/// Returns value with type unsigned.
//==============================================================================
unsigned JChValues::GetValueUint(const std::string &name,bool optional,unsigned v)const{
  unsigned ipos=CheckValueType(name,TP_Uint,optional);
  return(ipos==UINT_MAX?v:LisValue[ipos].vuint);
}

//==============================================================================
/// Returns value with type double.
//==============================================================================
double JChValues::GetValueDouble(const std::string &name,bool optional,double v)const{
  unsigned ipos=CheckValueType(name,TP_Double,optional);
  return(ipos==UINT_MAX?v:LisValue[ipos].vdouble);
}

//==============================================================================
/// Returns value with type tint3.
//==============================================================================
tint3 JChValues::GetValueInt3(const std::string &name,bool optional,tint3 v)const{
  unsigned ipos=CheckValueType(name,TP_Int3,optional);
  return(ipos==UINT_MAX?v:LisValue[ipos].vint3);
}

//==============================================================================
/// Returns value with type tuint3.
//==============================================================================
tuint3 JChValues::GetValueUint3(const std::string &name,bool optional,tuint3 v)const{
  unsigned ipos=CheckValueType(name,TP_Uint3,optional);
  return(ipos==UINT_MAX?v:LisValue[ipos].vuint3);
}

//==============================================================================
/// Returns value with type tdouble3.
//==============================================================================
tdouble3 JChValues::GetValueDouble3(const std::string &name,bool optional,tdouble3 v)const{
  unsigned ipos=CheckValueType(name,TP_Double3,optional);
  return(ipos==UINT_MAX?v:LisValue[ipos].vdouble3);
}

//==============================================================================
/// Returns value.
//==============================================================================
const JChValues::StValue* JChValues::GetValue(unsigned ipos)const{
  if(ipos>=GetCount())Run_Exceptioon("Number of requested value is invalid.");
  return(&(LisValue[ipos]));
}


//##############################################################################
//# JChBase
//##############################################################################
//==============================================================================
/// Throws exception related to a file or not.
//==============================================================================
void JChBase::RunExceptioon(const std::string &srcfile,int srcline
  ,const std::string &classname,const std::string &method
  ,const std::string &msg,const std::string &file)const
{
  std::string tx;
  if(srcfile.empty())tx=fun::PrintStr("\n*** Exception (%s::%s)\n",ClassName.c_str(),method.c_str());
  else tx=fun::PrintStr("\n*** Exception (%s::%s) at %s:%d\n",ClassName.c_str(),method.c_str(),fun::GetPathLevels(srcfile,3).c_str(),srcline);
  if(!msg.empty())tx=tx+fun::PrintStr("Text: %s\n",msg.c_str());
  if(!file.empty())tx=tx+fun::PrintStr("File: %s\n",file.c_str());
  printf("%s\n",tx.c_str());
  fflush(stdout);
  throw string("#")+tx;
}


//##############################################################################
//# JChBody
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChBody::JChBody(unsigned idb,std::string idname,TpBody type,word mkbound)
  :Idb(idb),IdName(idname),Type(type),MkBound(mkbound)
{
  ClassName="JChBody";
}

//==============================================================================
/// Destructor.
//==============================================================================
JChBody::~JChBody(){
  Reset();
}

//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChBody::CopyFrom(const JChBody &src){
  ResetRefs();
  Values=src.Values;
  UseFea=src.UseFea;
  Mass=src.Mass;
  Center=src.Center;
  Inertia=src.Inertia;
  MotionFree=src.MotionFree;
  TranslationFree=src.TranslationFree;
  RotationFree=src.RotationFree;
  LinearVelini=src.LinearVelini;
  AngularVelini=src.AngularVelini;
  ModelFile=src.ModelFile;
  ModelNormal=src.ModelNormal;
  Kfric=src.Kfric;
  Sfric=src.Sfric;
  Restitu=src.Restitu;
  Young=src.Young;
  Poisson=src.Poisson;
  ImposeFric=src.ImposeFric;
  ScaleForce=src.ScaleForce;
  VarScaleForce=src.VarScaleForce;
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChBody::Reset(){
  ResetRefs();
  Values.Reset();
  UseFea=false; //<vs_chronofea>
  Mass=DBL_MAX;
  Center=TDouble3(DBL_MAX);
  Inertia=TMatrix3d(DBL_MAX);
  MotionFree=true;
  TranslationFree=RotationFree=TInt3(1);
  LinearVelini=AngularVelini=TFloat3(0);
  ModelFile="";
  ModelNormal=NorNull;
  Kfric=Sfric=Restitu=Young=Poisson=FLT_MAX;
  ImposeFric=false;
  ScaleForce=TFloat3(FLT_MAX);
  VarScaleForce=false;
}

//==============================================================================
/// Returns data type in text.
//==============================================================================
std::string JChBody::TypeToStr(TpBody type){
  string tx="???";
  switch(type){
    case JChBody::BD_Floating:  tx="Floating";  break;
    case JChBody::BD_Moving:    tx="Moving";    break;
    case JChBody::BD_Fixed:     tx="Fixed";     break;
  }
  return(tx);
}

//==============================================================================
/// Returns model normal in text.
//==============================================================================
std::string JChBody::NormalToStr(TpModelNormal tnor){
  string tx="???";
  switch(tnor){
    case JChBody::NorOriginal:  tx="Original";  break;
    case JChBody::NorInvert:    tx="Invert";    break;
    case JChBody::NorTwoFace:   tx="TwoFace";   break;
  }
  return(tx);
}

//==============================================================================
/// Adds link reference.
//==============================================================================
void JChBody::AddLinkRef(const JChLink* link){
  unsigned ipos=0;
  for(;ipos<GetLinkRefCount() && LinkRefs[ipos]!=link;ipos++);
  if(ipos<GetLinkRefCount())Run_Exceptioon("Number of requested reference is invalid.");
  LinkRefs.push_back((JChLink*)link);
}

//==============================================================================
/// Returns link reference.
//==============================================================================
const JChLink* JChBody::GetLinkRef(unsigned ipos)const{
  if(ipos>=GetLinkRefCount())Run_Exceptioon("Number of requested reference is invalid.");
  return(LinkRefs[ipos]);
}

//==============================================================================
/// Sets parameters for collisions using Simple or Smooth Contacts.
//==============================================================================
void JChBody::SetCollisionData(float kfric,float sfric,float restitu,float young,float poisson){
  Kfric=kfric; Sfric=sfric; Restitu=restitu; Young=young; Poisson=poisson;
}


//==============================================================================
/// Sets initial velocities.
//==============================================================================
void JChBody::SetVelIni(tfloat3 linvelini,tfloat3 angvelini){
  //-Initial velocity.
  LinearVelini=linvelini; 
  AngularVelini=angvelini;
}


//##############################################################################
//# JChBodyFloating
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChBodyFloating::JChBodyFloating(unsigned idb,std::string idname,word mkbound)
  :JChBody(idb,idname,BD_Floating,mkbound)
{
  ClassName="JChBodyFloating";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChBodyFloating::JChBodyFloating(const JChBodyFloating &src)
  :JChBody(src.Idb,src.IdName,BD_Floating,src.MkBound)
{
  ClassName="JChBodyFloating";
  Reset();
  CopyFrom(src);
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChBodyFloating::Reset(){
  JChBody::Reset();
  InputData=false;
  InputFace=InputFomegaAce=TFloat3(0);
  InputLinearVel=InputAngularVel=TFloat3(FLT_MAX);
  OutputCenter=TDouble3(0);
  OutputVel=OutputOmega=TFloat3(0);
}

//==============================================================================
/// Sets floating data.
//==============================================================================
void JChBodyFloating::SetFloatingData(double mass,tdouble3 center,tmatrix3d inertia
  ,tint3 translationfree,tint3 rotationfree,tfloat3 linvelini,tfloat3 angvelini)
{
  Mass=mass;
  Center=center;
  Inertia=inertia;
  //-Motion constraints configuration.
  TranslationFree=translationfree;
  RotationFree=rotationfree;
  MotionFree=(TranslationFree==TInt3(1) && RotationFree==TInt3(1));
  //-Initial velocity. Check if the velocities were initialised before (for FEA).
  if(LinearVelini ==TFloat3(0))LinearVelini =linvelini; 
  if(AngularVelini==TFloat3(0))AngularVelini=angvelini;
}

//##############################################################################
//# JChBodyMoving
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChBodyMoving::JChBodyMoving(unsigned idb,std::string idname,word mkbound,double mass)
  :JChBody(idb,idname,BD_Moving,mkbound)
{
  ClassName="JChBodyMoving";
  Reset();
  Mass=mass;
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChBodyMoving::JChBodyMoving(const JChBodyMoving &src)
  :JChBody(src.Idb,src.IdName,BD_Moving,src.MkBound)
{
  ClassName="JChBodyMoving";
  Reset();
  CopyFrom(src);
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChBodyMoving::Reset(){
  JChBody::Reset();
  MotionType=MV_None;
  MotionSimple=TDouble3(0);
  MotionMatrix=TMatrix4d(0);
  MotionDt=0;
}

//<vs_chronofea_ini>
//##############################################################################
//# JChNodeFEA
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChNodeFea::JChNodeFea(unsigned ref,tdouble3 pos,double mass,bool fixed
  ,tfloat3 linvelini,tfloat3 angvelini)
  :Ref(ref),Pos(pos),Mass(mass),Fixed(fixed),LinearVelini(linvelini)
  ,AngularVelini(angvelini)
{
#ifdef DISABLE_CHRONO_FEA
  Run_Exceptioon(fun::PrintStr("The use of FEA is not available."));
#endif // DISABLE_CHRONO_FEA
  ClassName="JChNodeFea";
}
//==============================================================================
/// Constructor for copies.
//==============================================================================
JChNodeFea::JChNodeFea(const JChNodeFea &src)
{
  ClassName="JChNodeFea";
  CopyFrom(src);
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChNodeFea::JChNodeFea()
{
  ClassName="JChNodeFea";
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChNodeFea::Reset(){
  Ref=UINT_MAX;
  Pos=TDouble3(UINT_MAX);
  LinearVelini=TFloat3(0);
  AngularVelini=TFloat3(0);
  Mass=0;
  Fixed=true;
}

//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChNodeFea::CopyFrom(const JChNodeFea &src){
  Ref=src.Ref;
  Pos=src.Pos;
  Mass=src.Mass;
  Fixed=src.Fixed;
  LinearVelini=src.LinearVelini;
  AngularVelini=src.AngularVelini;
}

void JChNodeFea::operator =(const JChNodeFea& other){
  CopyFrom(other);
}


//==============================================================================
/// DEBUG: Show the data of the object
//==============================================================================
void JChNodeFea::VisuConfig()const{
  printf("\n==> %s:\n",ClassName.c_str());
  printf("      Ref..........: %u\n",Ref);
  printf("      Pos..........: %s\n",fun::Double3gStr(Pos).c_str());
  printf("      Mass.........: %g\n",Mass);
  printf("      Fixed........: %s\n",Fixed?"TRUE":"FALSE");
  printf("      LinearVelIni.: %s\n",fun::Float3gStr(LinearVelini).c_str());
  printf("      AngularVelIni: %s\n",fun::Float3gStr(AngularVelini).c_str());
}

//##############################################################################
//# JChBodyFea
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChBodyFea::JChBodyFea(unsigned idb,std::string idname,TpBodyFea typefea,word mkbound)
  :JChBodyFloating(idb,idname,mkbound),TypeFea(typefea)
{
#ifdef DISABLE_CHRONO_FEA
  Run_Exceptioon(fun::PrintStr("The use of FEA is not available."));
#endif // DISABLE_CHRONO_FEA
  ClassName="JChBodyFea";
  Reset();
  PointA=JChNodeFea();
  PointB=JChNodeFea();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChBodyFea::JChBodyFea(const JChBodyFea &src)
  :JChBodyFloating(src.Idb,src.IdName,src.MkBound),TypeFea(src.GetTypeFea())
{
  ClassName="JChBodyFea";
  Reset();
  PointA=JChNodeFea();
  PointB=JChNodeFea();
  CopyFrom(src);
}

//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChBodyFea::CopyFrom(const JChBodyFea &src){
  PointA=src.PointA;
  PointB=src.PointB;
  SegCount=src.SegCount;
  NodeCount=src.NodeCount;
  TypeFea=src.TypeFea;
  UseLinLoads=src.UseLinLoads;
  Curvature=src.Curvature;
  Radius=src.Radius;
  Collision=src.Collision;
  UseGravity=src.UseGravity;
  Shape=src.Shape;
  Order=src.Order;
  Build=src.Build;
  Fixed=src.Fixed;
  YoungMod=src.YoungMod;
  Size=src.Size;
  //-Copies arrays
  {
    AllocateMemory();
    memcpy(Pos   ,src.Pos   ,sizeof(tdouble3)*NodeCount);
    memcpy(Force ,src.Force ,sizeof(tdouble3)*NodeCount);
    memcpy(Torque,src.Torque,sizeof(tdouble3)*NodeCount);
    memcpy(Ace   ,src.Ace   ,sizeof(tdouble3)*NodeCount);
    memcpy(Vel   ,src.Vel   ,sizeof(tdouble3)*NodeCount);
    memcpy(Load  ,src.Load  ,sizeof(tdouble3)*SegCount );
    memcpy(Rot   ,src.Rot   ,sizeof(tdouble4)*NodeCount);
  } 
  JChBody::CopyFrom(src);
}

//==============================================================================
/// Destructor.
//==============================================================================
JChBodyFea::~JChBodyFea()
{
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChBodyFea::Reset() {
  Radius=0; SegCount=0; NodeCount=0;
  UseFea=true;
  Pos=NULL; Force=NULL; Torque=NULL; Vel=NULL;	Ace=NULL; Load=NULL; Rot=NULL;
  Collision.collisionMode=TpCollisionFea::Mesh_Mesh;
  Collision.overlap=0;
  UseGravity=false;
  Order=JChBodyFea::TpOrder::Linear; //-Linear by default
  Build=JChBodyFea::TpBuild::Auto;   //-Auto by default
  Shape=TpShape::Circular;           //-Circular by default
  UseLinLoads=false;
  Fixed=false;
}

//==============================================================================
/// Reserves memory for vectors
//==============================================================================
void JChBodyFea::AllocateMemory(){
  Pos=NULL; Force=NULL; Torque=NULL; Vel=NULL;	Ace=NULL; Load=NULL; Rot=NULL;
  if(NodeCount && SegCount){
    try{
      Pos   =new tdouble3[NodeCount];
      Force =new tdouble3[NodeCount];
      Torque=new tdouble3[NodeCount];
      Vel   =new tdouble3[NodeCount];
      Ace   =new tdouble3[NodeCount];
      Load  =new tdouble3[SegCount ];
      Rot   =new tdouble4[NodeCount];
    }
    catch(const std::bad_alloc){ Run_Exceptioon(fun::PrintStr("Could not allocate the requested memory.")); }
    memset(Pos   ,0,sizeof(tdouble3)*NodeCount);
    memset(Force ,0,sizeof(tdouble3)*NodeCount);
    memset(Torque,0,sizeof(tdouble3)*NodeCount);
    memset(Vel   ,0,sizeof(tdouble3)*NodeCount);
    memset(Ace   ,0,sizeof(tdouble3)*NodeCount);
    memset(Load  ,0,sizeof(tdouble3)*SegCount );
    ResetRot();
  }else Run_Exceptioon(fun::PrintStr("NodeCount and SegCount were not initialised."));

}

//==============================================================================
///Set the orderfrom a unsigned argument
//==============================================================================
void JChBodyFea::SetOrder(const unsigned o){
  switch(o){
    case TpOrder::Linear:     Order=TpOrder::Linear;   break;
    case TpOrder::Quadratic:  Order=TpOrder::Quadratic;break;
    case TpOrder::Cubic:      Order=TpOrder::Cubic;    break;
    default: fun::Run_ExceptioonFun(fun::PrintStr("The order %d is not allowed.",o));
  }
}

//==============================================================================
///Set the building mode from a unsigned argument
//==============================================================================
void JChBodyFea::SetBuild(const unsigned b){
  switch(b){
    case TpBuild::Auto:     Build=TpBuild::Auto;    break;
    case TpBuild::Manual:   Build=TpBuild::Manual;  break;
    default: fun::Run_ExceptioonFun(fun::PrintStr("The building mode %d is not allowed.",b));
  }
}

//==============================================================================
///Set the shape from a unsigned argument
//==============================================================================
void JChBodyFea::SetShape(const unsigned s){
  switch(s){
    case TpShape::Circular:    Shape=TpShape::Circular;    break;
    case TpShape::Rectangular: Shape=TpShape::Rectangular; break;
    default: fun::Run_ExceptioonFun(fun::PrintStr("The shape %d is not allowed.",s));
  }
}

//==============================================================================
///Set the collision mode from a unsigned argument
//==============================================================================
void JChBodyFea::SetCollisionMode(const unsigned c){
  switch(c){
    case TpCollisionFea::Mesh_RigidBody:  Collision.collisionMode=TpCollisionFea::Mesh_RigidBody;break;
    case TpCollisionFea::Mesh_Mesh:       Collision.collisionMode=TpCollisionFea::Mesh_Mesh;		 break;
    default: fun::Run_ExceptioonFun(fun::PrintStr("The collision mode %d is not allowed.",c));
  }
}

//==============================================================================
///Returns the required position
//==============================================================================
tdouble3 JChBodyFea::GetPos(const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  return(Pos[n]);
}

//==============================================================================
///Returns the required force
//==============================================================================
tdouble3 JChBodyFea::GetForce(const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  return(Force[n]);
}

//==============================================================================
///Returns the required torque
//==============================================================================
tdouble3 JChBodyFea::GetTorque(const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  return(Torque[n]);
}


//==============================================================================
///Returns the required velocity
//==============================================================================
tdouble3 JChBodyFea::GetVel(const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  return(Vel[n]);
}

//==============================================================================
///Returns the required acceleration
//==============================================================================
tdouble3 JChBodyFea::GetAce(const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  return(Ace[n]);
}

//==============================================================================
///Returns the required load
//==============================================================================
tdouble3 JChBodyFea::GetLoad(const unsigned n){
  if(n<0||n>=SegCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",SegCount-1,n));
  return(Load[n]);
}

//==============================================================================
///Returns the node rotation quaternion.
//==============================================================================
tdouble4 JChBodyFea::GetRot(const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  return(Rot[n]);
}

//==============================================================================
///Updates the position for the index of node sent
//==============================================================================
void JChBodyFea::UpdatePos(const tdouble3 p,const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  Pos[n]=p;
}

//==============================================================================
///Updates the node positions
//==============================================================================
void JChBodyFea::UpdatePos(const tdouble3 *p){
  if(!p)fun::Run_ExceptioonFun(fun::PrintStr("Pos array is not allocated."));
  memcpy(Pos,p,sizeof(tdouble3)*NodeCount);
}

//==============================================================================
///Updates the node force
//==============================================================================
void JChBodyFea::UpdateForce(const tdouble3 f,const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  Force[n]=f;
}

//==============================================================================
///Updates the force
//==============================================================================
void JChBodyFea::UpdateForce(const tdouble3 *f){
  if(!f)fun::Run_ExceptioonFun(fun::PrintStr("Force array is not allocated."));
  memcpy(Force,f,sizeof(tdouble3)*NodeCount);
}

//==============================================================================
///Updates the node torque
//==============================================================================
void JChBodyFea::UpdateTorque(const tdouble3 f,const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  Torque[n]=f;
}

//==============================================================================
///Updates the torque
//==============================================================================
void JChBodyFea::UpdateTorque(const tdouble3 *t){
  if(!t)fun::Run_ExceptioonFun(fun::PrintStr("Torque array is not allocated."));
  memcpy(Torque,t,sizeof(tdouble3)*NodeCount);
}

//==============================================================================
///Updates the node velocity
//==============================================================================
void JChBodyFea::UpdateVel(const tdouble3 v,const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  Vel[n]=v;
}

//==============================================================================
///Updates the velocity
//==============================================================================
void JChBodyFea::UpdateVel(const tdouble3 *v){
  if(!v)fun::Run_ExceptioonFun(fun::PrintStr("Vel array is not allocated."));
  memcpy(Vel,v,sizeof(tdouble3)*NodeCount);
}

//==============================================================================
///Updates the node acceleration
//==============================================================================
void JChBodyFea::UpdateAce(const tdouble3 a,const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  Ace[n]=a;
}

//==============================================================================
///Updates the acceleration
//==============================================================================
void JChBodyFea::UpdateAce(const tdouble3 *a){
  if(!a)fun::Run_ExceptioonFun(fun::PrintStr("Ace array is not allocated."));
  memcpy(Ace,a,sizeof(tdouble3)*NodeCount);
}

//==============================================================================
///Updates the beam linear load
//==============================================================================
void JChBodyFea::UpdateLoad(const tdouble3 l,const unsigned n){
  if(n<0||n>=SegCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",SegCount,n));
  Load[n]=l;
}

//==============================================================================
///Updates the beam linear load
//==============================================================================
void JChBodyFea::UpdateLoad(const tdouble3 *l){
  if(!l)fun::Run_ExceptioonFun(fun::PrintStr("Load array is not allocated."));
  memcpy(Load,l,sizeof(tdouble3)*SegCount);
}

//==============================================================================
///Updates the node rotation quaternion.
//==============================================================================
void JChBodyFea::UpdateRot(const tdouble4 r,const unsigned n){
  if(n<0||n>=NodeCount)fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",NodeCount-1,n));
  Rot[n]=r;
}

//==============================================================================
///Updates the node rotation quaternions.
//==============================================================================
void JChBodyFea::UpdateRot(const tdouble4 *r){
  if(!r)fun::Run_ExceptioonFun(fun::PrintStr("Rot array is not allocated."));
  memcpy(Rot,r,sizeof(tdouble4)*NodeCount);
}

//==============================================================================
/// Relocates the nodes according the edges
//==============================================================================
void JChBodyFea::RelocateNodes(){
  const tdouble3 pos0=GetFirstPos();
  const tdouble3 pos1=GetLastPos();
  for(unsigned n=1;n<NodeCount;n++) {
    const double eta=(double)n/(double)(NodeCount-1);
    const tdouble3 pos=pos0+(pos1-pos0)*eta;
    Pos[n]=pos;
  }
}

//==============================================================================
/// Calculates the number of nodes in function of the segment number 
/// and the order value.
//==============================================================================
void JChBodyFea::CalculateNodes(const double dp){
  if(Build==JChBodyFea::Auto){ //-Auto
    if(SegCount<=0)  Run_Exceptioon("Number of Segments cannot be 0. Set a value before call this function.");
    if(Order<=0||Order>3)Run_Exceptioon("Order value must be 1=linear, 2=quadratic or 3=cubic. Set a value before  call this function.");
    NodeCount=(unsigned)SegCount+Order;
    if(NodeCount<=SegCount)Run_Exceptioon("Node calculation error.");
  }else if(Build==JChBodyFea::Manual){//-Manual
      const tdouble3 dist=fun::Double3ToAbs(PointB.GetPos()-PointA.GetPos()); //-Distance between points. | Distancia entre puntos.
      tdouble3 dir=fdsch::VecUnitary(dist);
      double length=0.0;
      if     (fun::IsEqual(dir,TDouble3(1,0,0),DBL_EPSILON))length=dist.x;
      else if(fun::IsEqual(dir,TDouble3(0,1,0),DBL_EPSILON))length=dist.y;
      else if(fun::IsEqual(dir,TDouble3(0,0,1),DBL_EPSILON))length=dist.z;
      else   fun::Run_ExceptioonFun(fun::PrintStr("Only the vector directions (1,0,0), (0,1,0) and (0,0,1) are allowed yet."));
      const double pcount=(length/dp)+1;     //-Number of nodes. | Numero de nodos.
      NodeCount=(unsigned)std::ceil(pcount); //-Number of nodes. | Numero de nodos.
      Order=TpOrder::Linear;
      SegCount=NodeCount-Order;
  }else  Run_Exceptioon("Mode of beam creation unknown.");
  if(NodeCount-1!=SegCount)Run_Exceptioon("The number of segments and nodes obtained is wrong.");
  AllocateMemory();
}


//==============================================================================
///Converts the enum type to string to show the Finite Element
//==============================================================================
std::string JChBodyFea::TypeFeaToStr()const{
  std::string tx="???";
  switch(TypeFea) {
    case TpBodyFea::BeamEuler: tx="BeamEuler";  break;
  }
  return (tx);
}

//==============================================================================
///Converts the shape of the beam to string
//==============================================================================
std::string JChBodyFea::ShapeToStr()const{
  std::string tx="???";
  switch(Shape) {
    case TpShape::Circular:     tx="Circular";    break;
    case TpShape::Rectangular:  tx="Rectangular";  break;
  }
  return (tx);
}

//==============================================================================
///Converts the order of the beam to string
//==============================================================================
std::string JChBodyFea::OrderToStr()const{
  std::string tx="???";
  switch(Order) {
    case TpOrder::Linear:    tx="Linear";			break;
    case TpOrder::Quadratic: tx="Quadratic";	break;
    case TpOrder::Cubic:     tx="Cubic";			break;
  }
  return (tx);
}

//==============================================================================
///Converts the moode of beam creation to string
//==============================================================================
std::string JChBodyFea::BuildToStr()const{
  std::string tx="???";
  switch(Build) {
    case TpBuild::Auto:     tx="Auto";			break;
    case TpBuild::Manual:   tx="Manual";		break;
  }
  return (tx);
}

//##############################################################################
//# JChBeamEuler
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChBeamEuler::JChBeamEuler(unsigned idb,std::string idname,word mkbound)
  :JChBodyFea(idb,idname,BeamEuler,mkbound)
{
  ClassName="JChBeamEuler";
  Reset();
  Section=new StSectionAdv();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChBeamEuler::Reset() {
  Section=NULL;
}

//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChBeamEuler::CopyFrom(const JChBeamEuler &src){
  Section=src.Section;

  JChBodyFea::CopyFrom(src);
}

//==============================================================================
/// Copies the struct values
//==============================================================================
void JChBeamEuler::SetSection(const StSectionAdv &src){
  if(Section!=&src){
    //Section->Alpha=src.Alpha;
    //Section->Centroid=src.Centroid;
    //Section->ShearCenter=src.ShearCenter;
    //Section->Height=src.Height;
    //Section->Width=src.Width;
    if(Shape==TpShape::Circular){
      Section->Radius=src.Radius;
      Section->Size=TDouble3(0);
    }
    else{
      Section->Radius=0;
      Section->Size=src.Size;
    }
    Section->Stiffness=src.Stiffness;
    Section->Poisson=src.Poisson;
    Section->Young=src.Young;
    Section->RaleyghDamping=src.RaleyghDamping;
    Section->Density=src.Density;
    Section->AxRigMul=src.AxRigMul;
  }
  JChBodyFea::YoungMod=Section->Young;
  JChBodyFea::Size=Section->Size;
  JChBodyFea::Radius=Section->Radius;
}

//##############################################################################
//# JChBodyFixed
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChBodyFixed::JChBodyFixed(unsigned idb,std::string idname,word mkbound)
  :JChBody(idb,idname,BD_Fixed,mkbound)
{
  ClassName="JChBodyFixed";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChBodyFixed::JChBodyFixed(const JChBodyFixed &src)
  :JChBody(src.Idb,src.IdName,BD_Fixed,src.MkBound)
{
  ClassName="JChBodyFixed";
  Reset();
  CopyFrom(src);
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChBodyFixed::Reset(){
  JChBody::Reset();
}


//##############################################################################
//# JChLink
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLink::JChLink(std::string name,TpLink type,unsigned idbody1,unsigned idbody2)
  :Name(name),Type(type),IdBody1(idbody1),IdBody2(idbody2){
  ClassName="JChLink";
}

//==============================================================================
/// Destructor.
//==============================================================================
JChLink::~JChLink(){
  Reset();
}

//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChLink::CopyFrom(const JChLink &src){
  ResetRefs();
  Values=src.Values;
  Stiffness=src.Stiffness;
  Damping=src.Damping;
  RotPoint=src.RotPoint;
  //RotPoint2=src.RotPoint2;
  RotVector=src.RotVector;
  Pointfb0=src.Pointfb0;
  Pointfb1=src.Pointfb1;
  SlidingVector=src.SlidingVector;
  RotVector2=src.RotVector2;
  RestLength=src.RestLength;
  SvSpring=src.SvSpring;
  CoulombDamping=src.CoulombDamping;
  VariableK=src.VariableK;
  VariableC=src.VariableC;
  UseLinConst=src.UseLinConst;
  UseRotConst=src.UseRotConst;
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChLink::Reset(){
  ResetRefs();
  Values.Reset();
  //RotAngle=DBL_MAX;
  RotPoint=TDouble3(DBL_MAX);
  //RotPoint2=TDouble3(DBL_MAX);
  RotVector=TDouble3(DBL_MAX);
  //Friction=DBL_MAX;
  Stiffness=Damping=0;
  Pointfb0=TDouble3(DBL_MAX);
  Pointfb1=TDouble3(DBL_MAX);
  SlidingVector=TDouble3(DBL_MAX);
  RotVector2=TDouble3(DBL_MAX);
  RestLength=DBL_MAX;
  SvSpring=StrSaveSpring();
  CoulombDamping=0;
  VariableK=VariableC=false;
  UseLinConst=UseRotConst=false;
}

//==============================================================================
/// Returns data type in text.
//==============================================================================
std::string JChLink::TypeToStr(TpLink type){
  string tx="???";
  switch(type){
    case JChLink::LK_Free:            tx="Free";           break;
    case JChLink::LK_Hinge:           tx="Hinge";           break;
    case JChLink::LK_Spheric:         tx="Spheric";         break;
    case JChLink::LK_PointLine:       tx="PointLine";       break;
    case JChLink::LK_LinearSpring:    tx="LinearSpring";    break;
    case JChLink::LK_CoulombDamping:  tx="CoulombDamping";  break;
    case JChLink::LK_Pulley:          tx="Pulley";          break;
    case JChLink::LK_PointFrame:      tx="PointFrame";      break;
    case JChLink::LK_FeaHinge:        tx="FeaHinge";        break;
  }
  return(tx);
}

//==============================================================================
/// Adds body reference.
//==============================================================================
void JChLink::AddBodyRef(const JChBody* body){
  unsigned ipos=0;
  for(;ipos<GetBodyRefCount() && BodyRefs[ipos]!=body;ipos++);
  if(ipos<GetBodyRefCount())Run_Exceptioon("Number of requested reference is invalid.");
  BodyRefs.push_back((JChBody*)body);
}

//==============================================================================
/// Returns link reference.
//==============================================================================
const JChBody* JChLink::GetBodyRef(unsigned ipos)const{
  if(ipos>=GetBodyRefCount())Run_Exceptioon("Number of requested reference is invalid.");
  return(BodyRefs[ipos]);
}

//##############################################################################
//# JChLinkLock
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkLock::JChLinkLock(std::string name,JChLink::TpLink type,unsigned idbody1
  ,unsigned idbody2)
  :JChLink(name,type,idbody1,idbody2){
  ClassName="JChLinkLock";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkLock::JChLinkLock(const JChLinkLock &src)
  :JChLink(src.Name,src.Type,src.IdBody1,src.IdBody2){
  ClassName="JChLinkLock";
  Reset();
  CopyFrom(src);
}

//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChLinkLock::CopyFrom(const JChLinkLock &src){
  JChLink::CopyFrom(src);
  LinStiffness=src.LinStiffness;
  LinDamping=src.LinDamping;
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChLinkLock::Reset(){
  JChLink::Reset();
  LinStiffness=LinDamping=0;
}


//##############################################################################
//# JChLinkFree
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkFree::JChLinkFree(std::string name,unsigned idbody1,unsigned idbody2)
  :JChLinkLock(name,LK_Free,idbody1,idbody2){
  ClassName="JChLinkFree";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkFree::JChLinkFree(const JChLinkFree &src)
  :JChLinkLock(src.Name,src.Type,src.IdBody1,src.IdBody2){
  ClassName="JChLinkFree";
  Reset();
  CopyFrom(src);
}

//##############################################################################
//# JChLinkHinge
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkHinge::JChLinkHinge(std::string name,unsigned idbody1,unsigned idbody2)
  :JChLinkLock(name,LK_Hinge,idbody1,idbody2){
  ClassName="JChLinkHinge";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkHinge::JChLinkHinge(const JChLinkHinge &src)
  :JChLinkLock(src.Name,src.Type,src.IdBody1,src.IdBody2){
  ClassName="JChLinkHinge";
  Reset();
  CopyFrom(src);
}

//##############################################################################
//# JChLinkSpheric
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkSpheric::JChLinkSpheric(std::string name,unsigned idbody1,unsigned idbody2)
  :JChLinkLock(name,LK_Spheric,idbody1,idbody2){
  ClassName="JChLinkSpheric";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkSpheric::JChLinkSpheric(const JChLinkSpheric &src)
  :JChLinkLock(src.Name,src.Type,src.IdBody1,src.IdBody2){
  ClassName="JChLinkSpheric";
  Reset();
  CopyFrom(src);
}

//##############################################################################
//# JChLinkPointLine
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkPointLine::JChLinkPointLine(std::string name,unsigned idbody1,unsigned idbody2)
  :JChLinkLock(name,LK_PointLine,idbody1,idbody2){
  ClassName="JChLinkPointLine";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkPointLine::JChLinkPointLine(const JChLinkPointLine &src)
  :JChLinkLock(src.Name,src.Type,src.IdBody1,src.IdBody2){
  ClassName="JChLinkPointLine";
  Reset();
  CopyFrom(src);
}

//##############################################################################
//# JChLinkLinearSpring
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkLinearSpring::JChLinkLinearSpring(std::string name,unsigned idbody1
  ,unsigned idbody2)
  :JChLink(name,LK_LinearSpring,idbody1,idbody2){
  ClassName="JChLinkLinearSpring";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkLinearSpring::JChLinkLinearSpring(const JChLinkLinearSpring &src)
  :JChLink(src.Name,src.Type,src.IdBody1,src.IdBody2){
  ClassName="JChLinkLinearSpring";
  Reset();
  CopyFrom(src);
}

//##############################################################################
//# JChLinkCoulombDamping
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkCoulombDamping::JChLinkCoulombDamping(std::string name,unsigned idbody1
  ,unsigned idbody2)
  :JChLink(name,LK_CoulombDamping,idbody1,idbody2){
  ClassName="JChLinkCoulombDamping";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkCoulombDamping::JChLinkCoulombDamping(const JChLinkCoulombDamping &src)
  :JChLink(src.Name,src.Type,src.IdBody1,src.IdBody2){
  ClassName="JChLinkCoulombDamping";
  Reset();
  CopyFrom(src);
}

//##############################################################################
//# JChLinkPulley
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkPulley::JChLinkPulley(std::string name,unsigned idbody1,unsigned idbody2)
  :JChLinkLock(name,LK_Pulley,idbody1,idbody2){
  ClassName="JChLinkPulley";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkPulley::JChLinkPulley(const JChLinkPulley &src)
  :JChLinkLock(src.Name,src.Type,src.IdBody1,src.IdBody2){
  ClassName="JChLinkPulley";
  Reset();
  CopyFrom(src);
}
//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChLinkPulley::CopyFrom(const JChLinkPulley &src){
  ResetRefs();
  Radius=src.Radius;
  Radius2=src.Radius2;
  JChLink::CopyFrom(src);
}

//<vs_chronofea_ini>
//##############################################################################
//# JChLinkPointFrame
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkPointFrame::JChLinkPointFrame(std::string name,unsigned idbody1,unsigned noderef)
  :JChLink(name,LK_PointFrame,idbody1,UINT_MAX){
  ClassName="JChLinkPointFrame";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkPointFrame::JChLinkPointFrame(const JChLinkPointFrame &src)
  :JChLink(src.Name,src.Type,src.IdBody1,UINT_MAX){
  ClassName="JChLinkPointFrame";
  Reset();
  CopyFrom(src);
}
//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChLinkPointFrame::CopyFrom(const JChLinkPointFrame &src){
  ResetRefs();
  NodeRef=src.NodeRef;
  JChLink::CopyFrom(src);
}

//##############################################################################
//# JChLinkFeaHinge
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChLinkFeaHinge::JChLinkFeaHinge(std::string name,unsigned idbody1,unsigned noderef)
  :JChLinkLock(name,LK_FeaHinge,idbody1,UINT_MAX){
  ClassName="JChLinkFeaHinge";
  Reset();
  NodeRef=noderef;
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChLinkFeaHinge::JChLinkFeaHinge(const JChLinkFeaHinge &src)
  :JChLinkLock(src.Name,src.Type,src.IdBody1,UINT_MAX){
  ClassName="JChLinkFeaHinge";
  Reset();
  NodeRef=src.NodeRef;
  CopyFrom(src);
}

//==============================================================================
/// Copy all data from another object.
//==============================================================================
void JChLinkFeaHinge::CopyFrom(const JChLinkFeaHinge &src){
  ResetRefs();
  NodeRef=src.NodeRef;
  JChLinkLock::CopyFrom(src);
}
//<vs_chronofea_end>

//##############################################################################
//# JChronoData
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChronoData::JChronoData(){
  ClassName="JChronoData";
  Reset();
}

//==============================================================================
/// Constructor for copies.
//==============================================================================
JChronoData::JChronoData(const JChronoData &src){
  ClassName="JChronoData";
  Reset();
  *this=src;
}

//==============================================================================
/// Destructor.
//==============================================================================
JChronoData::~JChronoData(){
  Reset();
}

//==============================================================================
/// Overload assignment operator.
//==============================================================================
JChronoData& JChronoData::operator=(const JChronoData &src){
  if(this!=&src){
    Reset();
    //-Copies general data.
    DataDir=src.DataDir;
    UseChronoNsc=src.UseChronoNsc;
    Dp=src.Dp;
    CollisionDp=src.CollisionDp;
    OmpThreads=src.OmpThreads;
    Solver=src.Solver;
    SolverAuto=src.SolverAuto;
    SolverMaxIterations=src.SolverMaxIterations;
    SolverTolerance=src.SolverTolerance;
    TimeStepper=src.TimeStepper;
    CollisionSystem=src.CollisionSystem;
    MaxPenetrationRecoverySpeed=src.MaxPenetrationRecoverySpeed;
    Substep=src.Substep;
    MatCoef=src.MatCoef;
    SmcParams=src.SmcParams;
    NscParams=src.NscParams;
    ExecMode=src.ExecMode;
    UseFea=src.UseFea;//<vs_chronofea>
    ContactMethod=src.ContactMethod;
    UseVarLinkCoeff=src.UseVarLinkCoeff;
    UseVarScaleForce=src.UseVarScaleForce;
    UseCollision=src.UseCollision;
    UseGravity=src.UseGravity;
    Gravity=src.Gravity;
    FtPause=src.FtPause;
    //-Copies bodies.
    for(unsigned c=0;c<src.GetBodyCount();c++){
      const JChBody *body=src.LisBody[c];
      if(body->Type==JChBody::BD_Floating){
        if(!body->GetUseFea()){
          JChBodyFloating *newbody=new JChBodyFloating(*(JChBodyFloating*)body);
          LisBody.push_back(newbody);
        }
        //<vs_chronofea_ini>
        else {//-For Finite Elements
          JChBodyFea *newbodyfea=(JChBodyFea*)body;
          if(newbodyfea->GetTypeFea()==JChBodyFea::BeamEuler) {       //-Beams Euler  
            JChBeamEuler *newbody=new JChBeamEuler(*(JChBeamEuler*)body);
            LisBody.push_back(newbody);
          }
        }
        //<vs_chronofea_end>
      }
      else if(body->Type==JChBody::BD_Moving){
        JChBodyMoving *newbody=new JChBodyMoving(*(JChBodyMoving*)body);
        LisBody.push_back(newbody);
      }
      else if(body->Type==JChBody::BD_Fixed){
        JChBodyFixed *newbody=new JChBodyFixed(*(JChBodyFixed*)body);
        LisBody.push_back(newbody);
      }
      else Run_Exceptioon("Class invalid for data copying body.");
    }
    //-Copies links.
    for(unsigned c=0;c<src.GetLinkCount();c++){
      const JChLink *link=src.LisLink[c];
      if(link->Type==JChLink::LK_Free){
        JChLinkFree *newlink=new JChLinkFree(*(JChLinkFree*)link);
        LisLink.push_back(newlink);
      }
      else if(link->Type==JChLink::LK_Hinge){
        JChLinkHinge *newlink=new JChLinkHinge(*(JChLinkHinge*)link);
        LisLink.push_back(newlink);
      }
      else if(link->Type==JChLink::LK_Pulley){
        JChLinkPulley *newlink=new JChLinkPulley(*(JChLinkPulley*)link);
        LisLink.push_back(newlink);
      }
      else if(link->Type==JChLink::LK_Spheric){
        JChLinkSpheric *newlink=new JChLinkSpheric(*(JChLinkSpheric*)link);
        LisLink.push_back(newlink);
      }
      else if(link->Type==JChLink::LK_PointLine){
        JChLinkPointLine *newlink=new JChLinkPointLine(*(JChLinkPointLine*)link);
        LisLink.push_back(newlink);
      }
      else if(link->Type==JChLink::LK_LinearSpring){
        JChLinkLinearSpring *newlink=new JChLinkLinearSpring(*(JChLinkLinearSpring*)link);
        LisLink.push_back(newlink);
      }
      else if(link->Type==JChLink::LK_CoulombDamping){
        JChLinkCoulombDamping *newlink=new JChLinkCoulombDamping(*(JChLinkCoulombDamping*)link);
        LisLink.push_back(newlink);
      }
      //<vs_chronofea_ini>
      else if(link->Type==JChLink::LK_PointFrame){
        JChLinkPointFrame *newlink=new JChLinkPointFrame(*(JChLinkPointFrame*)link);
        LisLink.push_back(newlink);
      }
      else if(link->Type==JChLink::LK_FeaHinge){
        JChLinkFeaHinge *newlink=new JChLinkFeaHinge(*(JChLinkFeaHinge*)link);
        LisLink.push_back(newlink);
      }
      //<vs_chronofea_end>
      else Run_Exceptioon("Class invalid for copying link.");
    }
    //<vs_chronofea_ini>
    //-Copies fea nodes.
    for(unsigned c=0;c<src.GetNodeCount();c++){
      const JChNodeFea *node=src.LisNode[c];
      JChNodeFea *newnode=new JChNodeFea(*(JChNodeFea*)node);
      LisNode.push_back(newnode);
    }
    //<vs_chronofea_end>

    Prepare();
  }
  return(*this);
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChronoData::Reset(){
  DataDir="";
  UseChronoNsc=false;
  Dp=0;
  CollisionDp=0.5;
  for(unsigned c=0;c<LisBody.size();c++)delete LisBody[c];
  for(unsigned c=0;c<LisLink.size();c++)delete LisLink[c];
  for(unsigned c=0;c<LisNode.size();c++)delete LisNode[c]; //<vs_chronofea>

  LisBody.clear();
  LisLink.clear();
  LisNode.clear();
  Solver=0;
  SolverAuto=true;
  SolverMaxIterations=0;
  SolverTolerance=0;
  TimeStepper=0;
  CollisionSystem=TpCollisionSystem::BULLET;
  MaxPenetrationRecoverySpeed=-1;
  Substep.Reset();
  MatCoef.Reset();
  SmcParams.Reset();
  NscParams.Reset();
  OmpThreads=1;
  ExecMode="";
  ContactMethod=NSC;
  UseFea=false; //<vs_chronofea>
  UseVarLinkCoeff=false;
  UseVarScaleForce=false;
  UseCollision=false;
  UseGravity=false;
  Gravity=TFloat3(0);
  FtPause=0;
}

//==============================================================================
/// Prepares and checks references.
//==============================================================================
void JChronoData::Prepare(){
  //-Configures bodies with its references to links.
  for(unsigned cb=0;cb<LisBody.size();cb++){
    JChBody *body=LisBody[cb];
    body->ResetRefs();
    for(unsigned ck=0;ck<LisLink.size();ck++){
      if(LisLink[ck]->IdBody1==body->Idb || LisLink[ck]->IdBody2==body->Idb)body->AddLinkRef(LisLink[ck]);
    }
  }
  //-Configures links with its references to bodies.
  for(unsigned ck=0;ck<LisLink.size();ck++){
    JChLink *link=LisLink[ck];
    link->ResetRefs();
    unsigned ipos1=BodyIndexById(link->IdBody1);
    unsigned ipos2=BodyIndexById(link->IdBody2);
    if(ipos1!=UINT_MAX)link->AddBodyRef(LisBody[ipos1]);
    else Run_Exceptioon("Link has reference to body invalid.");
    if(ipos2!=UINT_MAX)link->AddBodyRef(LisBody[ipos2]);
  }
}

//==============================================================================
/// Prepares and checks references.
//==============================================================================
void JChronoData::CheckData(){
  if(!LisBody.size())Run_Exceptioon("There are no defined bodies to use Chrono.");
  //-Checks floating body data.
  for(unsigned cb=0;cb<LisBody.size();cb++){
    if(LisBody[cb]->Type==JChBody::BD_Floating){
      const JChBodyFloating *body=(const JChBodyFloating *)LisBody[cb];
      if(body->GetMass()==DBL_MAX || body->GetCenter()==TDouble3(DBL_MAX) || body->GetInertia()==TMatrix3d(DBL_MAX))
        Run_Exceptioon(string("BodyFloating \'")+body->IdName+"\' without data from floating body with mkbound.");
    }
    else if(LisBody[cb]->Type==JChBody::BD_Moving){
      const JChBodyMoving *body=(const JChBodyMoving *)LisBody[cb];
      if(body->GetMass()==DBL_MAX || body->GetCenter()==TDouble3(DBL_MAX))
        Run_Exceptioon(string("BodyMoving \'")+body->IdName+"\' without mass or center data.");
    }
  }
}

//==============================================================================
/// Returns error for adding a new body.
//==============================================================================
std::string JChronoData::CheckAddBodyError(unsigned idb,std::string idname,word mkbound)const{
  if(idname=="NULL")return(fun::PrintStr("Id=\'%s\' is invalid.",idname.c_str()));
  if(BodyIndexById(idb)!=UINT_MAX)return(fun::PrintStr("Idb code %u is already in use for other body.",idb));
  if(BodyIndexByName(idname)!=UINT_MAX)return(fun::PrintStr("Id=\'%s\' is already in use for other body.",idname.c_str()));
  if(BodyIndexByMkBound(mkbound)!=UINT_MAX)return(fun::PrintStr("MkBound %u is already in use for other body with id=\'%s\'.",mkbound,LisBody[BodyIndexByMkBound(mkbound)]->IdName.c_str()));
  return("");
}

//<vs_chronofea_ini>
//==============================================================================
/// Returns error for adding a new node.
//==============================================================================
std::string JChronoData::CheckAddNodeError(const unsigned ref)const{
  if(NodeIndexByRef(ref)!=UINT_MAX)
    return(fun::PrintStr("ref %u is already in use for other node.",ref));
  return("");
}
//<vs_chronofea_end>

//==============================================================================
/// Add new BodyFloating.
//==============================================================================
JChBodyFloating* JChronoData::AddBodyFloating(unsigned idb,std::string idname
  ,word mkbound,std::string fileinfo){
  JChBodyFloating* body=NULL;
  const string errtx=CheckAddBodyError(idb,idname,mkbound);
  if(!errtx.empty())Run_ExceptioonFile(errtx,fileinfo);
  body=new JChBodyFloating(idb,idname,mkbound);
  LisBody.push_back(body);
  return(body);
}

//==============================================================================
/// Add new BodyMoving.
//==============================================================================
JChBodyMoving* JChronoData::AddBodyMoving(unsigned idb,std::string idname
  ,word mkbound,double mass,std::string fileinfo){
  JChBodyMoving* body=NULL;
  const string errtx=CheckAddBodyError(idb,idname,mkbound);
  if(!errtx.empty())Run_ExceptioonFile(errtx,fileinfo);
  body=new JChBodyMoving(idb,idname,mkbound,mass);
  LisBody.push_back(body);
  return(body);
}

//==============================================================================
/// Add new BodyFixed.
//==============================================================================
JChBodyFixed* JChronoData::AddBodyFixed(unsigned idb,std::string idname
  ,word mkbound,std::string fileinfo){
  JChBodyFixed* body=NULL;
  const string errtx=CheckAddBodyError(idb,idname,mkbound);
  if(!errtx.empty())Run_ExceptioonFile(errtx,fileinfo);
  body=new JChBodyFixed(idb,idname,mkbound);
  LisBody.push_back(body);
  return(body);
}

//==============================================================================
/// Add new LinkFree.
//==============================================================================
JChLinkFree* JChronoData::AddLinkFree(std::string name,unsigned idbody1
  ,unsigned idbody2,std::string fileinfo){
  JChLinkFree* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX)
    Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkFree(name,idbody1,idbody2);
  LisLink.push_back(link);
  return(link);
}
//==============================================================================
/// Add new LinkHinge.
//==============================================================================
JChLinkHinge* JChronoData::AddLinkHinge(std::string name,unsigned idbody1
  ,unsigned idbody2,std::string fileinfo){
  JChLinkHinge* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX)
    Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkHinge(name,idbody1,idbody2);
  LisLink.push_back(link);
  return(link);
}

//==============================================================================
/// Add new LinkPulley.
//==============================================================================
JChLinkPulley* JChronoData::AddLinkPulley(std::string name,unsigned idbody1
  ,unsigned idbody2,std::string fileinfo){
  JChLinkPulley* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX)
    Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkPulley(name,idbody1,idbody2);
  LisLink.push_back(link);
  return(link);
}

//==============================================================================
/// Add new LinkSpheric.
//==============================================================================
JChLinkSpheric* JChronoData::AddLinkSpheric(std::string name,unsigned idbody1
  ,unsigned idbody2,std::string fileinfo){
  JChLinkSpheric* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX)
    Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkSpheric(name,idbody1,idbody2);
  LisLink.push_back(link);
  return(link);
}

//==============================================================================
/// Add new LinkPointLine.
//==============================================================================
JChLinkPointLine* JChronoData::AddLinkPointLine(std::string name,unsigned idbody1,unsigned idbody2,std::string fileinfo){
  JChLinkPointLine* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX)
    Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkPointLine(name,idbody1,idbody2);
  LisLink.push_back(link);
  return(link);
}

//==============================================================================
/// Add new LinkLinearSpring.
//==============================================================================
JChLinkLinearSpring* JChronoData::AddLinkLinearSpring(std::string name,unsigned idbody1
  ,unsigned idbody2,std::string fileinfo){
  JChLinkLinearSpring* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX)
    Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkLinearSpring(name,idbody1,idbody2);
  LisLink.push_back(link);
  return(link);
}

//==============================================================================
/// Add new LinkCoulombDamping.
//==============================================================================
JChLinkCoulombDamping* JChronoData::AddLinkCoulombDamping(std::string name
  ,unsigned idbody1,unsigned idbody2,std::string fileinfo){
  JChLinkCoulombDamping* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX
     )Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkCoulombDamping(name,idbody1,idbody2);
  LisLink.push_back(link);
  return(link);
}

//<vs_chronofea_ini>
//==============================================================================
/// Add new LinkPointFrame.
//==============================================================================
JChLinkPointFrame* JChronoData::AddLinkPointFrame(std::string name,unsigned idbody1
  ,unsigned noderef,std::string fileinfo){
  JChLinkPointFrame* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX)
    Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkPointFrame(name,idbody1,noderef);
  LisLink.push_back(link);
  return(link);
}

//==============================================================================
/// Add new LinkFeaHinge.
//==============================================================================
JChLinkFeaHinge* JChronoData::AddLinkFeaHinge(std::string name,unsigned idbody1
  ,unsigned noderef,std::string fileinfo){
  JChLinkFeaHinge* link=NULL;
  if(LinkIndexByName(name)!=UINT_MAX)
    Run_ExceptioonFile(fun::PrintStr("Name=\'%s\' is already in use for other Link.",name.c_str()),fileinfo);
  link=new JChLinkFeaHinge(name,idbody1,noderef);
  LisLink.push_back(link);
  return(link);
}

//==============================================================================
/// Add new BeamEulerFloating.
//==============================================================================
JChBeamEuler* JChronoData::AddBeamEulerFloating(unsigned idb,std::string idname
  ,word mkbound,std::string fileinfo){
  JChBeamEuler* body=NULL;
  const string errtx=CheckAddBodyError(idb,idname,mkbound);
  if(!errtx.empty())Run_ExceptioonFile(errtx,fileinfo);
  body=new JChBeamEuler(idb,idname,mkbound);
  LisBody.push_back(body);
  return(body);
}

//==============================================================================
/// Add new NodeFea.
//==============================================================================
JChNodeFea* JChronoData::AddNodeFea(std::string fileinfo,unsigned ref,tdouble3 pos
  ,double mass,bool fixed,tfloat3 linvelini,tfloat3 angvelini){
  JChNodeFea* node=NULL;
  if(ref==UINT_MAX)ref=GetNextNodeRef();
  const string errtx=CheckAddNodeError(ref);
  if(!errtx.empty())Run_ExceptioonFile(errtx,fileinfo);
  node=new JChNodeFea(ref,pos,mass,fixed,linvelini,angvelini);
  LisNode.push_back(node);
  return(node);
}

//==============================================================================
/// Return a new reference for a node.
//==============================================================================
unsigned JChronoData::GetNextNodeRef(){
  unsigned ipos=0;
  unsigned maxref=0;
  for(;ipos<GetNodeCount()&&LisNode[ipos]->GetRef()>maxref;ipos++)
    maxref=LisNode[ipos]->GetRef();
  return(maxref+1);
}
//<vs_chronofea_end>
 
//==============================================================================
/// Returns position in LisBody (UINT_MAX when it was not found).
//==============================================================================
unsigned JChronoData::BodyIndexById(unsigned idb)const{
  unsigned ipos=0;
  for(;ipos<GetBodyCount()&&LisBody[ipos]->Idb!=idb;ipos++);
  return(ipos<GetBodyCount()?ipos:UINT_MAX);
}

//==============================================================================
/// Returns position in LisBody (UINT_MAX when it was not found).
//==============================================================================
unsigned JChronoData::BodyIndexByMkBound(word mkbound)const{
  unsigned ipos=0;
  for(;ipos<GetBodyCount()&&LisBody[ipos]->MkBound!=mkbound;ipos++);
  return(ipos<GetBodyCount()?ipos:UINT_MAX);
}

//==============================================================================
/// Returns position in LisBody (UINT_MAX when it was not found).
//==============================================================================
unsigned JChronoData::BodyIndexByName(const std::string &name)const{
  unsigned ipos=0;
  for(;ipos<GetBodyCount()&&LisBody[ipos]->IdName!=name;ipos++);
  return(ipos<GetBodyCount()?ipos:UINT_MAX);
}

//==============================================================================
/// Returns position in LisLink (UINT_MAX when it was not found).
//==============================================================================
unsigned JChronoData::LinkIndexByName(const std::string &name)const{
  unsigned ipos=0;
  for(;ipos<GetLinkCount()&&LisLink[ipos]->Name!=name;ipos++);
  return(ipos<GetLinkCount()?ipos:UINT_MAX);
}

//<vs_chronofea_ini>
//==============================================================================
/// Returns position in LisNode (UINT_MAX when it was not found).
//==============================================================================
unsigned JChronoData::NodeIndexByRef(unsigned ref)const{
  unsigned ipos=0;
  for(;ipos<GetNodeCount()&&LisNode[ipos]->GetRef()!=ref;ipos++);
  return(ipos<GetNodeCount()?ipos:UINT_MAX);
}
//<vs_chronofea_end>

//==============================================================================
/// Returns the requested body.
//==============================================================================
JChBody* JChronoData::GetBody(unsigned ipos)const{
  if(ipos>=GetBodyCount())Run_Exceptioon("Number of requested body is invalid.");
  return(LisBody[ipos]);
}

//==============================================================================
/// Returns position in LisBody (UINT_MAX when it was not found).
//==============================================================================
unsigned JChronoData::GetPosBody(const JChBody* body)const{
  unsigned ipos=0;
  if(!body)Run_Exceptioon("The requested body is invalid.");
  for(;ipos<GetBodyCount()&&LisBody[ipos]->MkBound!=body->MkBound;ipos++);
  return(ipos<GetBodyCount()?ipos:UINT_MAX);
}

//==============================================================================
/// Returns the requested body by mkbound.
//==============================================================================
const JChBody* JChronoData::GetBodyByMk(word mkbound)const{
  const unsigned ipos=BodyIndexByMkBound(mkbound);
  if(ipos>=GetBodyCount())Run_Exceptioon("Mk of requested body is invalid.");
  return(LisBody[ipos]);
}

//==============================================================================
/// Returns true if the requested body belongs to any TpLink
//==============================================================================
bool JChronoData::BodyBelongsLink(const unsigned idBody1,JChLink::TpLink type)const{
  std::vector<const JChLink*> links_tp=GetLinkByTp(type);
  for(unsigned l=0;l<links_tp.size();l++){
    const JChLink* link=links_tp[l];
    if(idBody1==link->IdBody1 || idBody1==link->IdBody2)return(true);
  }
  return(false);
}

//<vs_chronofea_ini>
//==============================================================================
/// Returns the requested node fea.
//==============================================================================
const JChNodeFea* JChronoData::GetNode(unsigned ipos)const{
  if(ipos>=GetNodeCount())Run_Exceptioon("Number of requested node is invalid.");
  return(LisNode[ipos]);
}
//==============================================================================
/// Returns the requested node Fea.
//==============================================================================
const JChNodeFea* JChronoData::GetNodeFeaByRef(unsigned ref)const{
  const unsigned ipos=NodeIndexByRef(ref);
  if(ipos>=GetNodeCount())Run_Exceptioon("Ref of requested node is invalid.");
  return(LisNode[ipos]);
}
//<vs_chronofea_end>

//==============================================================================
/// Returns the requested link.
//==============================================================================
std::vector<const JChLink*> JChronoData::GetLinkByTp(JChLink::TpLink type)const{
  std::vector<const JChLink*> links_tp;
  for(unsigned l=0;l<GetLinkCount();l++)if(GetLink(l)->Type==type)links_tp.push_back(GetLink(l));
  return(links_tp);
}

//==============================================================================
/// Returns the requested link.
//==============================================================================
JChLink* JChronoData::GetLink(unsigned ipos)const{
  if(ipos>=GetLinkCount())Run_Exceptioon("Number of requested link is invalid.");
  return(LisLink[ipos]);
}

//==============================================================================
/// Returns the position of the requested link.
//==============================================================================
unsigned JChronoData::GetPosLink(const JChLink *link)const{
  if(!link)Run_Exceptioon("The link object is missing.");
  unsigned l;
  for(l=0;l<GetLinkCount() && LisLink[l]!=link;l++);
  if(l>=GetLinkCount())Run_Exceptioon("The requested link was not found.");
  return(l);
}

//==============================================================================
/// Returns bodyfloating object with indicated mkbound.
//==============================================================================
const JChBodyFloating* JChronoData::GetBodyFloating(word mkbound)const{
  const unsigned ipos=BodyIndexByMkBound(mkbound);
  if(ipos<GetBodyCount() && LisBody[ipos]->Type!=JChBody::BD_Floating)Run_Exceptioon("Body with indicated Mk is not a floating body.");
  return(ipos==UINT_MAX?NULL:(const JChBodyFloating*)LisBody[ipos]);
}

//==============================================================================
/// Returns bodymoving object with indicated mkbound.
//==============================================================================
const JChBodyMoving* JChronoData::GetBodyMoving(word mkbound)const{
  const unsigned ipos=BodyIndexByMkBound(mkbound);
  if(ipos<GetBodyCount() && LisBody[ipos]->Type!=JChBody::BD_Moving)Run_Exceptioon("Body with indicated Mk is not a moving body.");
  return(ipos==UINT_MAX?NULL:(const JChBodyMoving*)LisBody[ipos]);
}

//==============================================================================
/// Returns bodyfixed object with indicated mkbound.
//==============================================================================
const JChBodyFixed* JChronoData::GetBodyFixed(word mkbound)const{
  const unsigned ipos=BodyIndexByMkBound(mkbound);
  if(ipos<GetBodyCount() && LisBody[ipos]->Type!=JChBody::BD_Fixed)Run_Exceptioon("Body with indicated Mk is not a fixed body.");
  return(ipos==UINT_MAX?NULL:(const JChBodyFixed*)LisBody[ipos]);
}

////==============================================================================
/////Returns the required node
////==============================================================================
//const JChronoData::StNode* JChronoData::GetStNode(const unsigned n)const{
//  if(!LisNode.size())fun::Run_ExceptioonFun("Cannot access to the required using the \'Automate\' mode. You should create manually a set of <nodes> instead of using <pointA> and <pointB>");
//  if(n<0||n>=(unsigned)LisNode.size())fun::Run_ExceptioonFun(fun::PrintStr("Index node is out of range. Expected: [0,%d]. Sent: %d.",(unsigned)LisNode.size()-1,n));
//  return(LisNode[n]);
//}

//==============================================================================
///Converts the enum type to string to show the solver
//==============================================================================
std::string JChronoData::SolverToStr()const{
  std::string tx=(SolverAuto? "Auto/": "");
  switch(Solver){
    case TpSolverType::BB:       tx+="Barzilai-Borwein";  break;
    case TpSolverType::MINRES:   tx+="MINimum RESidual";  break;
    default:                     tx+="???";               break;
  }
  return (tx);
}

//==============================================================================
///Converts the enum type to string to show the timestepper
//==============================================================================
std::string JChronoData::TimeStepperToStr()const{
  std::string tx="???";
  switch (TimeStepper){
    case TpTStepperType::EULER_IL:  tx="Euler Implicit Linearized";   break;
    case TpTStepperType::HHT:       tx="Hilber-Hughes-Taylor";        break;
    default:                        tx="???";                         break;
  }
  return (tx);
}

//==============================================================================
///Converts the collision system type to string
//==============================================================================
std::string JChronoData::CollisionSystemToStr()const{
  std::string tx="???";
  switch (CollisionSystem){
    case TpCollisionSystem::BULLET:     tx="Bullet";     break;
    case TpCollisionSystem::MULTICORE:  tx="Multicore";  break;
    default:                            tx="???";        break;
  }
  return (tx);
}

//==============================================================================
///Converts the contact method type to string
//==============================================================================
std::string JChronoData::ContactMethodToStr()const{
  std::string tx="???";
  switch (ContactMethod){
    case TpContactMethod::NSC:  tx="Non-Smooth Contacts (NSC)";  break;
    case TpContactMethod::SMC:  tx="SMooth Contacts (SMC)";  break;
  }
  return (tx);
}
