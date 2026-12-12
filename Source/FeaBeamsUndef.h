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

/// \file FeaBeamsUndef.h \brief Declares the empty class \ref FeaBeam.

#ifdef DISABLE_CHRONO_FEA
#ifndef __FeaBeamsUndef__
#define __FeaBeamsUndef__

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

  FeaBeams(){};  ///Constructor
  ~FeaBeams(){}; ///Destructor

  std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>> GetFeaNodeList(){return (NULL);}///<Returns the Fea Node List
  std::shared_ptr<chrono::fea::ChMesh> GetGbMesh() { return (NULL);} ///<Returns a Global Mesh

  FeaBeam* GetFeaBeam(const unsigned n){};    ///<Returns a FeaBeam by index
  FeaBeam* GetFeaBeam(const std::string n){}; ///<Returns a FeaBeam by IdName

  void ConfigNodes(const JChronoData chdata){};
  void AddFeaBeam(JChBodyFea* body,bool simulate2d,const double dp){};

};

//##############################################################################
//# FeaBeam
//##############################################################################
/// \brief Manages the info of Finite Elements between DualSPHysics and Chrono.
class FeaBeam{
public:
  typedef enum { Generic,Euler }TpFeaBeam;  ///<Type of feabeams allowed
public:

  FeaBeam(JChBodyFea* bodyFea,const TpFeaBeam tpfeabeam,bool simulate2d,const double dp){};
  ~FeaBeam(){};

  JChBodyFea* GetBodyFea()const{ return(NULL);         } ///<Returns the BodyFea from DualSPHysics
  std::string GetIdName() const{ return(""); } ///<Returns the string name of BodyFea

  std::shared_ptr<chrono::ChLoadContainer> GetLoadContainer()const{ return(NULL); } ///<Returns the Chrono LoadContainer

  void TransferForces(const tfloat3 fcoef){};
  void TransferData(double dt=0.0){};
  bool CheckDisplacement(const double max,const double dt){};
  void ApplyInitialVel(){};

  double GetPointR()const{return(0);}   ///<Returns the radius of the point to compute the collision
  void   SetPointR(const double p){}///<Establishes the radius of the point to compute the collision

  double GetUseLinLoads()const{return(0);}///<Returns the if the use of linear loads is enabled or not
  void   SetUseLinLoads( bool u){}    ///<Establishes the use or not of linear loads

  std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>>  GetNodes()const{return (NULL);}///<Returns the list of FE nodes
};

//##############################################################################
//# BeamEuler
//##############################################################################
/// \brief Manages the info of Finite Elements type Euler between DualSPHysics and Chrono.
class BeamEuler : public FeaBeam {
public:
  BeamEuler(JChBodyFea* bodyFea,bool simulate2d,const double dp
            ,std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>> feanodelist
            ,std::shared_ptr<chrono::fea::ChMesh> gbmesh){};
  ~BeamEuler(){};	

  std::shared_ptr<chrono::fea::ChBuilderBeamEuler> GetChBuilder()const{ return(NULL); }	///<Returns the Chrono Builder

  void Reset(){};
  void Config(std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>> feanodelist,std::shared_ptr<chrono::fea::ChMesh> gbmesh){};

};
//<vs_chronofea_end>
#endif // !__FeaBeamsUndef__
#endif // !DISABLE_CHRONO_FEA