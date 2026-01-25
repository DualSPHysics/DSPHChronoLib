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
// Author: Ivan Martinez-Estevez
// =============================================================================

#ifndef CHLINKPOINTROTFRAME_H
#define CHLINKPOINTROTFRAME_H

#include "chrono/fea/ChLinkNodeFrame.h"
#include "chrono/fea/ChNodeFEAxyzrot.h"

namespace chrono {

namespace fea {

/// @addtogroup fea_constraints
/// @{

/// Class for creating a constraint between an FEA node of ChNodeFEAxyzrot type
/// and a ChBodyFrame (frame) object.
/// The node position is enforced to coincide to a given position associated
/// with the ChBodyFrame.

class ChApi ChLinkNodeRotFrame : public ChLinkNodeFrame {

  private:
    std::shared_ptr<fea::ChNodeFEAxyzrot> m_node;

  public:
    ChLinkNodeRotFrame() {};
    ChLinkNodeRotFrame(const ChLinkNodeRotFrame& other);
    ~ChLinkNodeRotFrame() {}

    /// "Virtual" copy constructor (covariant return type).
    virtual ChLinkNodeRotFrame* Clone() const override { return new ChLinkNodeRotFrame(*this); }
    
    ///Get constraint violations
    virtual ChVectorDynamic<> GetConstraintViolation() const override;  //<vs_dsphchanges>: Add virtual

    //
    // STATE FUNCTIONS
    //

    virtual void IntLoadConstraint_C(const unsigned int off,
                                     ChVectorDynamic<>& Qc,
                                     const double c,
                                     bool do_clamp,
                                     double recovery_clamp) override;

    // Override/implement system functions of ChPhysicsItem
    // (to assemble/manage data for system solver)

    virtual void ConstraintsBiLoad_C(double factor = 1, double recovery_clamp = 0.1, bool do_clamp = false) override;
    virtual void ConstraintsBiLoad_Ct(double factor = 1) override;
    virtual void LoadConstraintJacobians() override;

    // Other functions



    /// Initialize this constraint, given the node and body frame to join.
    /// The attachment position is the actual position of the node (unless otherwise defined, using the optional 'pos'
    /// parameter). The node and body must belong to the same ChSystem.
    int Initialize(std::shared_ptr<ChNodeFEAxyzrot> node,  ///< xyz node (point) to join
                   std::shared_ptr<ChBodyFrame> body,   ///< body (frame) to join
                   const ChVector3d* pos = 0            ///< attachment position in absolute coordinates
    );

    /// Get the connected xyz node (point).
    std::shared_ptr<fea::ChNodeFEAxyzrot> GetConstrainedNode() { return m_node; }
};

/// @} fea_constraints

}  // end namespace fea
}  // end namespace chrono

#endif
