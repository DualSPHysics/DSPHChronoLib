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
// =============================================================================

#include "chrono/physics/ChLinkCoulombDamping.h"

namespace chrono {

// Register into the object factory, to enable run-time dynamic creation and persistence
CH_FACTORY_REGISTER(ChLinkCoulombDamping)

ChLinkCoulombDamping::ChLinkCoulombDamping()
    : ChLinkTSDA(), m_coulomb_damping(0.0){} //<vs_dsphchanges>: Add Coulomb's force

ChLinkCoulombDamping::ChLinkCoulombDamping(const ChLinkCoulombDamping& other) : ChLinkTSDA(other) {
    m_coulomb_damping = other.m_coulomb_damping; //<vs_dsphchanges>: Add Coulomb's force
}

ChLinkCoulombDamping* ChLinkCoulombDamping::Clone() const {
    return new ChLinkCoulombDamping(*this);
}


void ChLinkCoulombDamping::Initialize(std::shared_ptr<ChBody> body1,
                            std::shared_ptr<ChBody> body2,
                            bool local,
                            const ChVector3d& loc1,
                            const ChVector3d& loc2,
                            double coulomb_damping){ //<vs_dsphchanges>: Add Coulomb's force
   ChLinkTSDA::Initialize(body1,
                          body2,
                          local,
                          loc1,
                          loc2);
    m_coulomb_damping = coulomb_damping; //<vs_dsphchanges>: Add Coulomb's force
}

// -----------------------------------------------------------------------------

void ChLinkCoulombDamping::ComputeQ(double time,                  // current time
                                    const ChState& state_x,       // state position to evaluate Q
                                    const ChStateDelta& state_w,  // state speed to evaluate Q
                                    ChVectorDynamic<>& Qforce     // output forcing vector
) {
    // Extract states and state derivatives for the two connected bodies
    ChFrameMoving<> bframe1;
    bframe1.SetCoordsys(state_x.segment(0, 7));
    bframe1.SetPosDt(state_w.segment(0, 3));
    bframe1.SetAngVelLocal(state_w.segment(3, 3));

    ChFrameMoving<> bframe2;
    bframe2.SetCoordsys(state_x.segment(7, 7));
    bframe2.SetPosDt(state_w.segment(6, 3));
    bframe2.SetAngVelLocal(state_w.segment(9, 3));

    // Extract internal ODE states
    if (m_variables) {
        m_states = state_w.segment(12, m_nstates);
    }

    // Calculate kinematics of the link
    m_aloc1 = bframe1.TransformPointLocalToParent(m_loc1);
    m_aloc2 = bframe2.TransformPointLocalToParent(m_loc2);

    ChVector3d avel1 = bframe1.PointSpeedLocalToParent(m_loc1);
    ChVector3d avel2 = bframe2.PointSpeedLocalToParent(m_loc2);

    ChVector3d dir = (m_aloc1 - m_aloc2).GetNormalized();
    m_length = (m_aloc1 - m_aloc2).Length();
    m_length_dt = Vdot(dir, avel1 - avel2);

    // Calculate force in the spring direction and convert to 3-D force.
    m_force = m_f - m_length_dt * (m_length_dt>=0?m_coulomb_damping:-m_coulomb_damping); // <vs_dsphchanges>: Add Coulomb's force. This is enough for link_coulombdamping

 ChVector3d Cforce = m_force * dir;

    // Load forcing terms acting on body1 (applied force is Cforce).
    auto atorque1 = Vcross(m_aloc1 - bframe1.GetPos(), Cforce);         // applied torque (absolute frame)
    auto ltorque1 = bframe1.TransformDirectionParentToLocal(atorque1);  // applied torque (local frame)
    Qforce.segment(0, 3) = Cforce.eigen();
    Qforce.segment(3, 3) = ltorque1.eigen();

    // Load forcing terms acting on body2 (applied force is -Cforce).
    auto atorque2 = Vcross(m_aloc2 - bframe2.GetPos(), -Cforce);        // applied torque (absolute frame)
    auto ltorque2 = bframe2.TransformDirectionParentToLocal(atorque2);  // applied torque (local frame)
    Qforce.segment(6, 3) = -Cforce.eigen();
    Qforce.segment(9, 3) = ltorque2.eigen();

    // Load ODE forcing term
    if (m_variables) {
        ChVectorDynamic<> rhs(m_nstates);
        m_ode_fun->CalculateRHS(time, m_states, rhs, *this);
        Qforce.segment(12, m_nstates) = rhs;
    }
}

}  // end namespace chrono
