// =============================================================================
// PROJECT CHRONO - http://projectchrono.org
//
// Copyright (c) 2014 projectchrono.org
// All rights reserved.
// =============================================================================
// Author: Ivan Martinez Estevez
// =============================================================================

#include "chrono/fea/ChLinkNodeRotFrame.h"

#include <algorithm>
#include <cassert>

namespace chrono {
namespace fea {

CH_FACTORY_REGISTER(ChLinkNodeRotFrame)

ChLinkNodeRotFrame::ChLinkNodeRotFrame() : m_react(VNULL), m_csys(CSYSNORM) {}

ChLinkNodeRotFrame::ChLinkNodeRotFrame(const ChLinkNodeRotFrame& other) : ChLinkBase(other) {
    m_react = other.m_react;
    m_csys = other.m_csys;
    m_node = other.m_node;
    m_body = other.m_body;
}

ChFrame<> ChLinkNodeRotFrame::GetFrameNodeAbs() const {
    return ChFrame<>(m_csys >> *m_body);
}

int ChLinkNodeRotFrame::Initialize(std::shared_ptr<ChNodeFEAxyzrot> node,
                                   std::shared_ptr<ChBodyFrame> body,
                                   const ChVector3d* pos) {
    assert(node && body);

    m_node = node;
    m_body = body;

    m_constraint1.SetVariables(&(node->Variables()), &(body->Variables()));
    m_constraint2.SetVariables(&(node->Variables()), &(body->Variables()));
    m_constraint3.SetVariables(&(node->Variables()), &(body->Variables()));

    const ChVector3d pos_abs = pos ? *pos : node->GetPos();
    SetAttachPositionInAbsoluteCoords(pos_abs);

    return true;
}

void ChLinkNodeRotFrame::Update(double time, bool update_assets) {
    ChPhysicsItem::Update(time, update_assets);
}

ChVectorDynamic<> ChLinkNodeRotFrame::GetConstraintViolation() const {
    ChMatrix33<> Arw(m_csys.rot >> m_body->GetRot());

    ChVector3d res = Arw.transpose() * (m_node->GetPos() - m_body->TransformPointLocalToParent(m_csys.pos));

    ChVectorN<double, 3> C;
    C(0) = res.x();
    C(1) = res.y();
    C(2) = res.z();

    return C;
}

//==============================================================================
// STATE BOOKKEEPING FUNCTIONS
//==============================================================================

void ChLinkNodeRotFrame::IntStateGatherReactions(const unsigned int off_L, ChVectorDynamic<>& L) {
    L(off_L + 0) = m_react.x();
    L(off_L + 1) = m_react.y();
    L(off_L + 2) = m_react.z();
}

void ChLinkNodeRotFrame::IntStateScatterReactions(const unsigned int off_L, const ChVectorDynamic<>& L) {
    m_react.x() = L(off_L + 0);
    m_react.y() = L(off_L + 1);
    m_react.z() = L(off_L + 2);
}

void ChLinkNodeRotFrame::IntLoadResidual_CqL(const unsigned int off_L,
                                             ChVectorDynamic<>& R,
                                             const ChVectorDynamic<>& L,
                                             const double c) {
    if (!IsActive())
        return;

    m_constraint1.AddJacobianTransposedTimesScalarInto(R, L(off_L + 0) * c);
    m_constraint2.AddJacobianTransposedTimesScalarInto(R, L(off_L + 1) * c);
    m_constraint3.AddJacobianTransposedTimesScalarInto(R, L(off_L + 2) * c);
}

void ChLinkNodeRotFrame::IntLoadConstraint_C(const unsigned int off_L,
                                             ChVectorDynamic<>& Qc,
                                             const double c,
                                             bool do_clamp,
                                             double recovery_clamp) {
    if (!IsActive())
        return;

    ChMatrix33<> Arw(m_csys.rot >> m_body->GetRot());

    ChVector3d res = Arw.transpose() * (m_node->GetPos() - m_body->TransformPointLocalToParent(m_csys.pos));

    ChVector3d cres = res * c;

    if (do_clamp) {
        cres.x() = std::min(std::max(cres.x(), -recovery_clamp), recovery_clamp);
        cres.y() = std::min(std::max(cres.y(), -recovery_clamp), recovery_clamp);
        cres.z() = std::min(std::max(cres.z(), -recovery_clamp), recovery_clamp);
    }

    Qc(off_L + 0) += cres.x();
    Qc(off_L + 1) += cres.y();
    Qc(off_L + 2) += cres.z();
}

void ChLinkNodeRotFrame::IntToDescriptor(const unsigned int off_v,
                                         const ChStateDelta& v,
                                         const ChVectorDynamic<>& R,
                                         const unsigned int off_L,
                                         const ChVectorDynamic<>& L,
                                         const ChVectorDynamic<>& Qc) {
    if (!IsActive())
        return;

    m_constraint1.SetLagrangeMultiplier(L(off_L + 0));
    m_constraint2.SetLagrangeMultiplier(L(off_L + 1));
    m_constraint3.SetLagrangeMultiplier(L(off_L + 2));

    m_constraint1.SetRightHandSide(Qc(off_L + 0));
    m_constraint2.SetRightHandSide(Qc(off_L + 1));
    m_constraint3.SetRightHandSide(Qc(off_L + 2));
}

void ChLinkNodeRotFrame::IntFromDescriptor(const unsigned int off_v,
                                           ChStateDelta& v,
                                           const unsigned int off_L,
                                           ChVectorDynamic<>& L) {
    if (!IsActive())
        return;

    L(off_L + 0) = m_constraint1.GetLagrangeMultiplier();
    L(off_L + 1) = m_constraint2.GetLagrangeMultiplier();
    L(off_L + 2) = m_constraint3.GetLagrangeMultiplier();
}

//==============================================================================
// SOLVER INTERFACE
//==============================================================================

void ChLinkNodeRotFrame::InjectConstraints(ChSystemDescriptor& descriptor) {
    if (!IsActive())
        return;

    descriptor.InsertConstraint(&m_constraint1);
    descriptor.InsertConstraint(&m_constraint2);
    descriptor.InsertConstraint(&m_constraint3);
}

void ChLinkNodeRotFrame::ConstraintsBiReset() {
    m_constraint1.SetRightHandSide(0.0);
    m_constraint2.SetRightHandSide(0.0);
    m_constraint3.SetRightHandSide(0.0);
}

void ChLinkNodeRotFrame::ConstraintsBiLoad_C(double factor, double recovery_clamp, bool do_clamp) {
    if (!IsActive())
        return;

    if (!m_node || !m_body)
        return;

    ChMatrix33<> Arw(m_csys.rot >> m_body->GetRot());

    ChVector3d res = Arw.transpose() * (m_node->GetPos() - m_body->TransformPointLocalToParent(m_csys.pos));

    if (do_clamp) {
        res.x() = std::min(std::max(res.x(), -recovery_clamp), recovery_clamp);
        res.y() = std::min(std::max(res.y(), -recovery_clamp), recovery_clamp);
        res.z() = std::min(std::max(res.z(), -recovery_clamp), recovery_clamp);
    }

    m_constraint1.SetRightHandSide(m_constraint1.GetRightHandSide() + factor * res.x());
    m_constraint2.SetRightHandSide(m_constraint2.GetRightHandSide() + factor * res.y());
    m_constraint3.SetRightHandSide(m_constraint3.GetRightHandSide() + factor * res.z());
}

void ChLinkNodeRotFrame::ConstraintsBiLoad_Ct(double factor) {
    // Nothing.
}

void ChLinkNodeRotFrame::LoadConstraintJacobians() {
    ChMatrix33<> Aro(m_csys.rot);
    ChMatrix33<> Aow(m_body->GetRot());
    ChMatrix33<> Arw = Aow * Aro;

    ChMatrix33<> Jxn = Arw.transpose();
    ChMatrix33<> Jxb = -Arw.transpose();

    ChStarMatrix33<> atilde(Aow.transpose() * (m_node->GetPos() - m_body->GetPos()));
    ChMatrix33<> Jrb = Aro.transpose() * atilde;

    // Node part.
    // ChNodeFEAxyzrot has translational coordinates first.
    // This link only constrains node translation, not node rotation.
    m_constraint1.Get_Cq_a().setZero();
    m_constraint2.Get_Cq_a().setZero();
    m_constraint3.Get_Cq_a().setZero();

    m_constraint1.Get_Cq_a().segment(0, 3) = Jxn.row(0);
    m_constraint2.Get_Cq_a().segment(0, 3) = Jxn.row(1);
    m_constraint3.Get_Cq_a().segment(0, 3) = Jxn.row(2);

    // Body part: translation + rotation contribution due to attachment offset.
    m_constraint1.Get_Cq_b().segment(0, 3) = Jxb.row(0);
    m_constraint2.Get_Cq_b().segment(0, 3) = Jxb.row(1);
    m_constraint3.Get_Cq_b().segment(0, 3) = Jxb.row(2);

    m_constraint1.Get_Cq_b().segment(3, 3) = Jrb.row(0);
    m_constraint2.Get_Cq_b().segment(3, 3) = Jrb.row(1);
    m_constraint3.Get_Cq_b().segment(3, 3) = Jrb.row(2);
}

void ChLinkNodeRotFrame::ConstraintsFetch_react(double factor) {
    m_react.x() = m_constraint1.GetLagrangeMultiplier() * factor;
    m_react.y() = m_constraint2.GetLagrangeMultiplier() * factor;
    m_react.z() = m_constraint3.GetLagrangeMultiplier() * factor;
}

void ChLinkNodeRotFrame::ArchiveOut(ChArchiveOut& archive_out) {
    // TODO
}

void ChLinkNodeRotFrame::ArchiveIn(ChArchiveIn& archive_in) {
    // TODO
}

}  // namespace fea
}  // namespace chrono