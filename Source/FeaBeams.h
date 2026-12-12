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

//:########################################################################################
//:# Cambios:
//:# =========
//:# - Creacion de la clase (29-04-2020).
//:# - Manejo de reserva de memoria migrado a otra clase (14-05-2020).
//:# - Modificacion del tipo de datos de los arrays que contienen informacion (14-05-2020).
//:# - Se incorpora una funcion para copiar las fuerzas de DSPH y aplicarlas
//:#   a los objetos de Chrono (15-05-2020).
//:# - Se incopora un puntero compartido al Builder de Chrono para el acceso a sus nodos 
//:#   para desacoplarlo de Mesh (21-05-2020).
//:# - Se modifica el tipo de datos del array Forces de FeaBeam (11-06-2020).
//:# - Se eliminan los arrays Forces, Velocities y Positions de esta clase y la tranferencia
//:#   de informacion se realiza mediante los arrays de la clase JChBodyFea (17-07-2020).
//:# - Las funciones ApplyForces() y TransferData() se convierten en funciones
//:#   virtuales puras (17-07-2020).
//:# - Se incorpora el atributo Simulate2D y Yref para restringir el movimiento en Y (17-07-2020).
//:# - Permite la construccion de beams en todas las direcciones (17-09-2020).
//:# - Permite formas rectangulares (30-09-2020).
//:# - Actualizacion de los desplazamientos de cada nodo para enviar a DSPH (18-09-2020).
//:# - Restablece las fuerzas del objeto FEA despues de mandarselas a Chrono (06-12-2020).
//:# - Se controlan las dimensiones del beam en funcion de la direccion para formas
//:#   geometricas rectangulares (08-12-2020).
//:# - Elimina codigo duplicado de la transferencia de datos entre DSPH y Chrono (25-01-2021).
//:# - Se agrega el uso de beams de tipo Euler (17-03-2021).
//:# - Se renombra la clase BuilderFEA por FeaBeam (29-06-2021).
//:# - Aplicar velocidades iniciales en los nodos (21-06-2022).
//:# - Aplicar cargas lineales a lo largo de los segmentos (27-06-2022).
//:########################################################################################

/// \file FeaBeam.h \brief Declares the class \ref FeaBeam.

#ifndef __FeaBeam__
#define __FeaBeam__

#ifdef DISABLE_CHRONO_FEA
#include "FeaBeamsUndef.h"
#else

#include <stdio.h>
#include <vector>
#include <memory>
#include "TypesDef.h"
#include "Functions.h"
#include "JChronoData.h"
#include "FunDSPHChrono.h"


class FeaBeam;
class FeaNode;
class BeamIga;
class BeamEuler;

namespace chrono {
  class ChLoadContainer;
  namespace fea{
    class ChMesh;
    class ChBuilderBeamEuler;
    class ChNodeFEAxyzrot;
    class ChNodeFEAbase;
    class ChElementBeamEuler;
    class ChLoadBeamWrenchDistributed;
  }
};

//<vs_chronofea_ini>
//##############################################################################
//# FeaBeams
//##############################################################################
/// \brief Manages a set of FeaBeam objects
class FeaBeams{
public:
  const std::string ClassName;          ///<Class name
private:
  unsigned BeamCount;                   ///<Number of FeaBeam objects stored in the vector
  unsigned NodeCount;                   ///<Number of NodeBeam objects stored in the vector
  std::vector<FeaBeam*> FeaBeamList;  	///<Vector of FeaBeam objects	defined in the Xml
  std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>> FeaEndNodeList;  ///<Vector of ChNodeFEAxyzrot		
  
  std::shared_ptr<chrono::fea::ChMesh> GbMesh;	///<Chrono global mesh that contains the FEA

  void Reset();
  void AddBeamEuler(JChBodyFea* body,bool simulate2d,const double dp);

public:
  FeaBeams();  ///Constructor
  ~FeaBeams(); ///Destructor

  const std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>>& GetFeaNodeList()const{return(FeaEndNodeList);}///<Returns the Fea Node List
  std::shared_ptr<chrono::fea::ChMesh> GetGbMesh()const{ return(GbMesh);} ///<Returns a Global Mesh
  unsigned GetNodeCount()const{ return(NodeCount); } ///<Returns the total number of nodes in all FEA beams.
  
  FeaBeam* GetFeaBeam(const unsigned n);    ///<Returns a FeaBeam by index
  FeaBeam* GetFeaBeam(const std::string n); ///<Returns a FeaBeam by IdName

  void ConfigNodes(const JChronoData &chdata);
  void AddFeaBeam(JChBodyFea* body,bool simulate2d,const double dp);

  void GetRestartState(unsigned feanodecount, unsigned* fearefs, tdouble3* feapos, double* fearot, tdouble3* feavel, tdouble3* feaomega, tdouble3* feaacc, tdouble3* fearotacc)const;
  void SetRestartState(unsigned feanodecount, const unsigned* fearefs, const tdouble3* feapos, const double* fearot, const tdouble3* feavel, const tdouble3* feaomega, const tdouble3* feaacc, const tdouble3* fearotacc);

};

//##############################################################################
//# FeaBeam
//##############################################################################
/// \brief Manages the info of Finite Elements between DualSPHysics and Chrono.
class FeaBeam{
public:
  typedef enum { Generic,Euler }TpFeaBeam;  ///<Type of feabeams allowed
protected:
  const std::string ClassName;    ///<Name of this class.
  const double Dp;                ///<Distance between particles [m].
  unsigned NodeCount;             ///<Number of nodes.
  unsigned SegCount;              ///<Number of segments or beams.
  JChBodyFea *BodyFea;            ///<BodyFea from DualSPHysics
  bool Simulate2D;                ///<True for 2D Simulations.
  const TpFeaBeam FeaBeamType;    ///<Type of FeaBeam.
  double Yref;                    ///<Reference at Y axis for 2D simulations.
  double PointR;                  ///<Point radius.
  //tdouble4 *RotIni;             ///<Initial rotation represented by quaternion. [ x=q.e1 y=q.e2 z=q.e3 w=q.e0 ].

  tdouble3 PointA;  ///<Position of the end node A in 3D [x,y,z].
  tdouble3 PointB;  ///<Position of the end node B in 3D [x,y,z].
  bool PointAFixed; ///<Indicates if the end node A is fixed.
  bool PointBFixed; ///<Indicates if the end node B is fixed.
  //bool Located;   ///<Indicates if the nodes where placed in the mesh domain.
  bool UseLinLoads; ///<Indicates if the use of linear loads is enabled.

  std::shared_ptr<chrono::ChLoadContainer> LoadContainer; ///<Chrono Load Container for linear forces
  std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>> NodeList;///<List of FEA nodes
  std::vector<std::shared_ptr<chrono::fea::ChLoadBeamWrenchDistributed>> LoadList;///<List of FEA loads

  void Reset();
  void CheckDataSize();
  void CreateNodes(const unsigned built,const tdouble3 dir,const std::shared_ptr<chrono::fea::ChMesh> gbmesh);
  void GetBeamSize(const tdouble3 dir,const tdouble3 size,double &wy,double &wz);
  void GetGlobalBeamSize(const tdouble3 dir,const tdouble3 size,double &wy,double &wz);
  //void SortNodes(const tdouble3 dir);
  void ForceOnNodes(const tfloat3 fcoef);
  void LinearLoads(const tfloat3 fcoef); 
  void TorqueOnNodes(const tfloat3 tcoef);

public:

  FeaBeam(JChBodyFea* bodyFea,const TpFeaBeam tpfeabeam,bool simulate2d,const double dp);
  ~FeaBeam();

  JChBodyFea* GetBodyFea()const{ return(BodyFea);         } ///<Returns the BodyFea from DualSPHysics
  std::string GetIdName() const{ return(BodyFea->IdName); } ///<Returns the string name of BodyFea
  unsigned GetNodeCount()const{ return(NodeCount); } ///<Returns the number of beam nodes.
  
  std::shared_ptr<chrono::ChLoadContainer> GetLoadContainer()const{ return(LoadContainer); } ///<Returns the Chrono LoadContainer

  void TransferForces(const tfloat3 fcoef);
  void TransferData(double dt=0.0);
  bool CheckDisplacement(const double max,const double dt);
  void ApplyInitialVel();
  
  double GetPointR()const{return(PointR);}   ///<Returns the radius of the point to compute the collision
  void   SetPointR(const double p){PointR=p;}///<Establishes the radius of the point to compute the collision

  double GetUseLinLoads()const{return(UseLinLoads);}///<Returns the if the use of linear loads is enabled or not
  void   SetUseLinLoads( bool u){UseLinLoads=u;}    ///<Establishes the use or not of linear loads

  const std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>>& GetNodes()const{return(NodeList);}///<Returns the list of FE nodes
};

//##############################################################################
//# BeamEuler
//##############################################################################
/// \brief Manages the info of Finite Elements type Euler between DualSPHysics and Chrono.
class BeamEuler : public FeaBeam {
private:
  std::shared_ptr<chrono::fea::ChBuilderBeamEuler> ChronoBuilder;	///<Chrono feabeam for FEA
  std::vector<std::shared_ptr<chrono::fea::ChElementBeamEuler>> BeamList;///<List of Euler-Bernoulli beams

public:
  BeamEuler(JChBodyFea* bodyFea,bool simulate2d,const double dp
            ,std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>> feanodelist
            ,std::shared_ptr<chrono::fea::ChMesh> gbmesh);
  ~BeamEuler();	

  std::shared_ptr<chrono::fea::ChBuilderBeamEuler> GetChBuilder()const{ return(ChronoBuilder); }	///<Returns the Chrono Builder

  void Reset();
  void Config(std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>> feanodelist,std::shared_ptr<chrono::fea::ChMesh> gbmesh);

};
//<vs_chronofea_end>
#endif // !DISABLE_CHRONO_FEA
#endif // !__BuilderBeam__
