// =============================================================================
// PROJECT CHRONO - http://projectchrono.org
//
// Copyright (c) 2014 projectchrono.org
// All rights reserved.
//
// Use of this source code is governed by a BSD-style license that can be found
// in the LICENSE file at the top level of the distribution and at
// http://projectchrono.org/license-chrono.txt.
//
// =============================================================================
// Author: Ivan Martinez Estevez
//
// Coulomb daming is based on a spring-damper-actuator (TSDA) 
// with Coulomb force (default, linear TSDA).
// =============================================================================

#ifndef CH_LINK_COULOMBDAMPING_H
#define CH_LINK_COULOMBDAMPING_H

#include "chrono/physics/ChLinkTSDA.h"

namespace chrono {

/// Class for Coulomb Damping spring-damper-actuator (TSDA) 

class ChApi ChLinkCoulombDamping : public ChLinkTSDA {
  
  public:
    ChLinkCoulombDamping();
    ChLinkCoulombDamping(const ChLinkCoulombDamping& other);
    ~ChLinkCoulombDamping(){};

    /// "Virtual" copy constructor (covariant return type).
    virtual ChLinkCoulombDamping* Clone() const override;

    /// Initialize the spring, specifying the two bodies to be connected, the location of the two anchor points of each
    /// body (each expressed in body or absolute coordinates), and the imposed rest length of the spring.
    void Initialize(std::shared_ptr<ChBody> body1,  ///< first body to link
                    std::shared_ptr<ChBody> body2,  ///< second body to link
                    bool local,                     ///< if true, point locations are relative to bodies
                    const ChVector3d& loc1,         ///< point on 1st body (rel. or abs., see flag above)
                    const ChVector3d& loc2,          ///< point on 2nd body (rel. or abs., see flag above)
                    double coulomb_damping = 0.0    ///< vs_dsphchanges>: Add Coulomb's force
      );

    /// Compute generalized forces Q given the packed states and state derivatives.
    void ComputeQ(double time,                  ///< current time
                  const ChState& state_x,       ///< state position to evaluate Q
                  const ChStateDelta& state_w,  ///< state speed to evaluate Q
                  ChVectorDynamic<>& Qforce     ///< output forcing vector
    );
    double m_coulomb_damping=0.0;    ///<vs_dsphchanges>: Add Coulomb's force
};

CH_CLASS_VERSION(ChLinkCoulombDamping, 0)

}  // end namespace chrono

#endif
