#include "chrono/fea/ChLinkNodeHinge.h"

#include "chrono/solver/ChSystemDescriptor.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cfloat>

namespace chrono {
namespace fea {

CH_FACTORY_REGISTER(ChLinkNodeHinge)

namespace {

inline double Dot(const ChVector3d& a, const ChVector3d& b) {
    return a.x() * b.x() + a.y() * b.y() + a.z() * b.z();
}

inline ChVector3d Cross(const ChVector3d& a, const ChVector3d& b) {
    return ChVector3d(a.y() * b.z() - a.z() * b.y(), a.z() * b.x() - a.x() * b.z(), a.x() * b.y() - a.y() * b.x());
}

inline double Clamp(double v, double vmin, double vmax) {
    return std::min(std::max(v, vmin), vmax);
}

inline ChVector3d AxisX(const ChMatrix33<>& A) {
    return A * ChVector3d(1, 0, 0);
}

inline ChVector3d AxisY(const ChMatrix33<>& A) {
    return A * ChVector3d(0, 1, 0);
}

inline ChVector3d AxisZ(const ChMatrix33<>& A) {
    return A * ChVector3d(0, 0, 1);
}

inline ChVector3d Normalize(const ChVector3d& v) {
    const double n = std::sqrt(Dot(v, v));

    if (!(n > 0.0) || !std::isfinite(n))
        return ChVector3d(0, 0, 0);

    return v / n;
}

}  // namespace

//==============================================================================

ChLinkNodeHinge::ChLinkNodeHinge()
    : m_frame_node(ChFrame<>()), m_frame_body(ChFrame<>()), m_krot(0.0), m_crot(0.0), m_rest_angle(0.0) {
    m_react.setZero();
}

//==============================================================================

ChLinkNodeHinge::ChLinkNodeHinge(const ChLinkNodeHinge& other) : ChLinkBase(other) {
    m_node = other.m_node;
    m_body = other.m_body;
    m_frame_node = other.m_frame_node;
    m_frame_body = other.m_frame_body;
    m_react = other.m_react;
    m_krot = other.m_krot;
    m_crot = other.m_crot;
    m_rest_angle = other.m_rest_angle;
}

//==============================================================================

int ChLinkNodeHinge::Initialize(std::shared_ptr<ChNodeFEAxyzrot> node,
                                std::shared_ptr<ChBodyFrame> body,
                                const ChFrame<>& frame_abs) {
    assert(node);
    assert(body);

    m_node = node;
    m_body = body;

    m_cpos_x.SetVariables(&(node->Variables()), &(body->Variables()));
    m_cpos_y.SetVariables(&(node->Variables()), &(body->Variables()));
    m_cpos_z.SetVariables(&(node->Variables()), &(body->Variables()));
    m_caxis_x.SetVariables(&(node->Variables()), &(body->Variables()));
    m_caxis_y.SetVariables(&(node->Variables()), &(body->Variables()));

    // Store hinge frame local to node.
    {
        ChFrame<> node_abs(node->GetPos(), node->GetRot());
        m_frame_node = node_abs.TransformParentToLocal(frame_abs);
    }

    // Store hinge frame local to body.
    {
        ChFrame<> body_abs(body->GetPos(), body->GetRot());
        m_frame_body = body_abs.TransformParentToLocal(frame_abs);
    }

    // Initial relative free angle is the rest angle.
    m_rest_angle = GetRelativeAngle();

    return true;
}

//==============================================================================

void ChLinkNodeHinge::Update(double time, bool update_assets) {
    ChPhysicsItem::Update(time, update_assets);
}

//==============================================================================

ChFrame<> ChLinkNodeHinge::GetFrameNodeAbs() const {
    ChFrame<> node_abs(m_node->GetPos(), m_node->GetRot());
    return node_abs.TransformLocalToParent(m_frame_node);
}

//==============================================================================

ChFrame<> ChLinkNodeHinge::GetFrameBodyAbs() const {
    ChFrame<> body_abs(m_body->GetPos(), m_body->GetRot());
    return body_abs.TransformLocalToParent(m_frame_body);
}

//==============================================================================

ChVector3d ChLinkNodeHinge::GetAxisAbs() const {
    const ChFrame<> fb = GetFrameBodyAbs();
    ChMatrix33<> Ab(fb.GetRot());
    return Normalize(AxisZ(Ab));
}

//==============================================================================

double ChLinkNodeHinge::GetRelativeAngle() const {
    const ChFrame<> fn = GetFrameNodeAbs();
    const ChFrame<> fb = GetFrameBodyAbs();

    ChMatrix33<> An(fn.GetRot());
    ChMatrix33<> Ab(fb.GetRot());

    const ChVector3d z = Normalize(AxisZ(Ab));

    ChVector3d xn = AxisX(An);
    ChVector3d xb = AxisX(Ab);

    // Project X axes onto plane normal to hinge axis.
    xn = Normalize(xn - z * Dot(xn, z));
    xb = Normalize(xb - z * Dot(xb, z));

    const double s = Dot(z, Cross(xb, xn));
    const double c = Clamp(Dot(xb, xn), -1.0, 1.0);

    return std::atan2(s, c);
}

//==============================================================================

double ChLinkNodeHinge::GetRelativeAngVel() const {
    const ChVector3d axis = GetAxisAbs();

    const ChVector3d wn = m_node->GetAngVelParent();
    const ChVector3d wb = m_body->GetAngVelParent();

    return Dot(wn - wb, axis);
}

//==============================================================================

ChVectorDynamic<> ChLinkNodeHinge::GetConstraintViolation() const {
    ChVectorN<double, 5> C;
    C.setZero();

    const ChFrame<> fn = GetFrameNodeAbs();
    const ChFrame<> fb = GetFrameBodyAbs();

    ChMatrix33<> An(fn.GetRot());
    ChMatrix33<> Ab(fb.GetRot());

    const ChVector3d pn = fn.GetPos();
    const ChVector3d pb = fb.GetPos();

    // Position error expressed in body hinge frame.
    const ChVector3d ep = Ab.transpose() * (pn - pb);

    C(0) = ep.x();
    C(1) = ep.y();
    C(2) = ep.z();

    // Hinge axis is local Z.
    const ChVector3d zn = AxisZ(An);
    const ChVector3d xb = AxisX(Ab);
    const ChVector3d yb = AxisY(Ab);

    // Align z_node with z_body.
    // These two equations leave free rotation around the hinge axis.
    C(3) = Dot(zn, xb);
    C(4) = Dot(zn, yb);

    return C;
}

//==============================================================================

void ChLinkNodeHinge::IntStateGatherReactions(const unsigned int off_L, ChVectorDynamic<>& L) {
    for (int i = 0; i < 5; ++i)
        L(off_L + i) = m_react(i);
}

//==============================================================================

void ChLinkNodeHinge::IntStateScatterReactions(const unsigned int off_L, const ChVectorDynamic<>& L) {
    for (int i = 0; i < 5; ++i)
        m_react(i) = L(off_L + i);
}

//==============================================================================

void ChLinkNodeHinge::IntLoadResidual_CqL(const unsigned int off_L,
                                          ChVectorDynamic<>& R,
                                          const ChVectorDynamic<>& L,
                                          const double c) {
    if (!IsActive())
        return;

    m_cpos_x.AddJacobianTransposedTimesScalarInto(R, L(off_L + 0) * c);
    m_cpos_y.AddJacobianTransposedTimesScalarInto(R, L(off_L + 1) * c);
    m_cpos_z.AddJacobianTransposedTimesScalarInto(R, L(off_L + 2) * c);

    m_caxis_x.AddJacobianTransposedTimesScalarInto(R, L(off_L + 3) * c);
    m_caxis_y.AddJacobianTransposedTimesScalarInto(R, L(off_L + 4) * c);
}

//==============================================================================

void ChLinkNodeHinge::IntLoadConstraint_C(const unsigned int off_L,
                                          ChVectorDynamic<>& Qc,
                                          const double c,
                                          bool do_clamp,
                                          double recovery_clamp) {
    if (!IsActive())
        return;

    ChVectorDynamic<> C = GetConstraintViolation();

    for (int i = 0; i < 5; ++i) {
        double v = C(i) * c;

        if (do_clamp)
            v = Clamp(v, -recovery_clamp, recovery_clamp);

        Qc(off_L + i) += v;
    }
}

//==============================================================================

bool ChLinkNodeHinge::ComputeSpringTorque(ChVector3d& torque_node_loc,
                                          ChVector3d& torque_body_loc,
                                          double& angle,
                                          double& omega,
                                          double& torque_value) const {
    torque_node_loc = ChVector3d(0, 0, 0);
    torque_body_loc = ChVector3d(0, 0, 0);
    angle = 0.0;
    omega = 0.0;
    torque_value = 0.0;

    if (!IsActive())
        return false;

    if (m_krot == 0.0 && m_crot == 0.0)
        return false;

    if (!std::isfinite(m_krot) || !std::isfinite(m_crot) || m_krot == DBL_MAX || m_crot == DBL_MAX)
        return false;

    angle = GetRelativeAngle() - m_rest_angle;
    omega = GetRelativeAngVel();

    torque_value = -m_krot * angle - m_crot * omega;

    if (!std::isfinite(torque_value))
        return false;

    const ChVector3d axis_abs = GetAxisAbs();
    const ChVector3d torque_abs = axis_abs * torque_value;

    ChMatrix33<> Anode(m_node->GetRot());
    ChMatrix33<> Abody(m_body->GetRot());

    torque_node_loc = Anode.transpose() * torque_abs;
    torque_body_loc = Abody.transpose() * (-torque_abs);

    return true;
}

//==============================================================================

void ChLinkNodeHinge::IntLoadResidual_F(const unsigned int off, ChVectorDynamic<>& R, const double c) {
    ChVector3d torque_node_loc;
    ChVector3d torque_body_loc;
    double angle;
    double omega;
    double torque_value;

    if (!ComputeSpringTorque(torque_node_loc, torque_body_loc, angle, omega, torque_value))
        return;

    const int off_node = m_node->Variables().GetOffset();
    const int off_body = m_body->Variables().GetOffset();

    if (m_node->Variables().IsActive() && off_node >= 0) {
        R(off_node + 3) += c * torque_node_loc.x();
        R(off_node + 4) += c * torque_node_loc.y();
        R(off_node + 5) += c * torque_node_loc.z();
    }

    if (m_body->Variables().IsActive() && off_body >= 0) {
        R(off_body + 3) += c * torque_body_loc.x();
        R(off_body + 4) += c * torque_body_loc.y();
        R(off_body + 5) += c * torque_body_loc.z();
    }
}

//==============================================================================

void ChLinkNodeHinge::IntToDescriptor(const unsigned int off_v,
                                      const ChStateDelta& v,
                                      const ChVectorDynamic<>& R,
                                      const unsigned int off_L,
                                      const ChVectorDynamic<>& L,
                                      const ChVectorDynamic<>& Qc) {
    if (!IsActive())
        return;

    m_cpos_x.SetLagrangeMultiplier(L(off_L + 0));
    m_cpos_y.SetLagrangeMultiplier(L(off_L + 1));
    m_cpos_z.SetLagrangeMultiplier(L(off_L + 2));

    m_caxis_x.SetLagrangeMultiplier(L(off_L + 3));
    m_caxis_y.SetLagrangeMultiplier(L(off_L + 4));

    m_cpos_x.SetRightHandSide(Qc(off_L + 0));
    m_cpos_y.SetRightHandSide(Qc(off_L + 1));
    m_cpos_z.SetRightHandSide(Qc(off_L + 2));

    m_caxis_x.SetRightHandSide(Qc(off_L + 3));
    m_caxis_y.SetRightHandSide(Qc(off_L + 4));
}

//==============================================================================

void ChLinkNodeHinge::IntFromDescriptor(const unsigned int off_v,
                                        ChStateDelta& v,
                                        const unsigned int off_L,
                                        ChVectorDynamic<>& L) {
    if (!IsActive())
        return;

    L(off_L + 0) = m_cpos_x.GetLagrangeMultiplier();
    L(off_L + 1) = m_cpos_y.GetLagrangeMultiplier();
    L(off_L + 2) = m_cpos_z.GetLagrangeMultiplier();

    L(off_L + 3) = m_caxis_x.GetLagrangeMultiplier();
    L(off_L + 4) = m_caxis_y.GetLagrangeMultiplier();
}

//==============================================================================

void ChLinkNodeHinge::InjectConstraints(ChSystemDescriptor& descriptor) {
    if (!IsActive())
        return;

    descriptor.InsertConstraint(&m_cpos_x);
    descriptor.InsertConstraint(&m_cpos_y);
    descriptor.InsertConstraint(&m_cpos_z);

    descriptor.InsertConstraint(&m_caxis_x);
    descriptor.InsertConstraint(&m_caxis_y);
}

//==============================================================================

void ChLinkNodeHinge::ConstraintsBiReset() {
    m_cpos_x.SetRightHandSide(0.0);
    m_cpos_y.SetRightHandSide(0.0);
    m_cpos_z.SetRightHandSide(0.0);

    m_caxis_x.SetRightHandSide(0.0);
    m_caxis_y.SetRightHandSide(0.0);
}

//==============================================================================

void ChLinkNodeHinge::ConstraintsBiLoad_C(double factor, double recovery_clamp, bool do_clamp) {
    if (!IsActive())
        return;

    ChVectorDynamic<> C = GetConstraintViolation();

    for (int i = 0; i < 5; ++i) {
        double v = factor * C(i);

        if (do_clamp)
            v = Clamp(v, -recovery_clamp, recovery_clamp);

        if (i == 0)
            m_cpos_x.SetRightHandSide(m_cpos_x.GetRightHandSide() + v);
        if (i == 1)
            m_cpos_y.SetRightHandSide(m_cpos_y.GetRightHandSide() + v);
        if (i == 2)
            m_cpos_z.SetRightHandSide(m_cpos_z.GetRightHandSide() + v);

        if (i == 3)
            m_caxis_x.SetRightHandSide(m_caxis_x.GetRightHandSide() + v);
        if (i == 4)
            m_caxis_y.SetRightHandSide(m_caxis_y.GetRightHandSide() + v);
    }
}

//==============================================================================

void ChLinkNodeHinge::ConstraintsBiLoad_Ct(double factor) {
    // No rheonomic constraints.
}

//==============================================================================

void ChLinkNodeHinge::ConstraintsFbLoadForces(double factor) {
    ChVector3d torque_node_loc;
    ChVector3d torque_body_loc;
    double angle;
    double omega;
    double torque_value;

    if (!ComputeSpringTorque(torque_node_loc, torque_body_loc, angle, omega, torque_value))
        return;

    if (m_node->Variables().IsActive()) {
        m_node->Variables().Force()(3) += factor * torque_node_loc.x();
        m_node->Variables().Force()(4) += factor * torque_node_loc.y();
        m_node->Variables().Force()(5) += factor * torque_node_loc.z();
    }

    if (m_body->Variables().IsActive()) {
        m_body->Variables().Force()(3) += factor * torque_body_loc.x();
        m_body->Variables().Force()(4) += factor * torque_body_loc.y();
        m_body->Variables().Force()(5) += factor * torque_body_loc.z();
    }
}

//==============================================================================

void ChLinkNodeHinge::LoadConstraintJacobians() {
    m_cpos_x.Get_Cq_a().setZero();
    m_cpos_y.Get_Cq_a().setZero();
    m_cpos_z.Get_Cq_a().setZero();

    m_caxis_x.Get_Cq_a().setZero();
    m_caxis_y.Get_Cq_a().setZero();

    m_cpos_x.Get_Cq_b().setZero();
    m_cpos_y.Get_Cq_b().setZero();
    m_cpos_z.Get_Cq_b().setZero();

    m_caxis_x.Get_Cq_b().setZero();
    m_caxis_y.Get_Cq_b().setZero();

    // -------------------------------------------------------------------------
    // Position constraints.
    // -------------------------------------------------------------------------
    const ChFrame<> fb = GetFrameBodyAbs();

    ChMatrix33<> Ab(fb.GetRot());

    const ChVector3d pn = m_node->GetPos();

    ChMatrix33<> Jxn = Ab.transpose();
    ChMatrix33<> Jxb = -Ab.transpose();

    ChStarMatrix33<> atilde(m_body->GetRot().RotateBack(pn - m_body->GetPos()));
    ChMatrix33<> Jrb(m_frame_body.GetRot().GetConjugate());
    Jrb = Jrb * atilde;

    // Node translational part.
    m_cpos_x.Get_Cq_a().segment(0, 3) = Jxn.row(0);
    m_cpos_y.Get_Cq_a().segment(0, 3) = Jxn.row(1);
    m_cpos_z.Get_Cq_a().segment(0, 3) = Jxn.row(2);

    // Body translational part.
    m_cpos_x.Get_Cq_b().segment(0, 3) = Jxb.row(0);
    m_cpos_y.Get_Cq_b().segment(0, 3) = Jxb.row(1);
    m_cpos_z.Get_Cq_b().segment(0, 3) = Jxb.row(2);

    // Body rotational part caused by hinge point offset.
    m_cpos_x.Get_Cq_b().segment(3, 3) = Jrb.row(0);
    m_cpos_y.Get_Cq_b().segment(3, 3) = Jrb.row(1);
    m_cpos_z.Get_Cq_b().segment(3, 3) = Jrb.row(2);

    // -------------------------------------------------------------------------
    // Rotational constraints.
    //
    // C3 = dot(z_node, x_body) = 0
    // C4 = dot(z_node, y_body) = 0
    //
    // These align the hinge axes and leave free rotation around the hinge axis.
    // -------------------------------------------------------------------------
    const ChFrame<> fn = GetFrameNodeAbs();

    ChMatrix33<> An_abs(fn.GetRot());
    ChMatrix33<> Ab_abs(fb.GetRot());

    const ChVector3d zn = AxisZ(An_abs);
    const ChVector3d xb = AxisX(Ab_abs);
    const ChVector3d yb = AxisY(Ab_abs);

    ChMatrix33<> Anode(m_node->GetRot());
    ChMatrix33<> Abody(m_body->GetRot());

    // ---- C3 = dot(z_node, x_body)
    {
        const ChVector3d Jn_abs = Cross(zn, xb);
        const ChVector3d Jb_abs = Cross(xb, zn);

        const ChVector3d Jn = Anode.transpose() * Jn_abs;
        const ChVector3d Jb = Abody.transpose() * Jb_abs;

        m_caxis_x.Get_Cq_a()(3) = Jn.x();
        m_caxis_x.Get_Cq_a()(4) = Jn.y();
        m_caxis_x.Get_Cq_a()(5) = Jn.z();

        m_caxis_x.Get_Cq_b()(3) = Jb.x();
        m_caxis_x.Get_Cq_b()(4) = Jb.y();
        m_caxis_x.Get_Cq_b()(5) = Jb.z();
    }

    // ---- C4 = dot(z_node, y_body)
    {
        const ChVector3d Jn_abs = Cross(zn, yb);
        const ChVector3d Jb_abs = Cross(yb, zn);

        const ChVector3d Jn = Anode.transpose() * Jn_abs;
        const ChVector3d Jb = Abody.transpose() * Jb_abs;

        m_caxis_y.Get_Cq_a()(3) = Jn.x();
        m_caxis_y.Get_Cq_a()(4) = Jn.y();
        m_caxis_y.Get_Cq_a()(5) = Jn.z();

        m_caxis_y.Get_Cq_b()(3) = Jb.x();
        m_caxis_y.Get_Cq_b()(4) = Jb.y();
        m_caxis_y.Get_Cq_b()(5) = Jb.z();
    }
}

//==============================================================================

void ChLinkNodeHinge::ConstraintsFetch_react(double factor) {
    m_react(0) = m_cpos_x.GetLagrangeMultiplier() * factor;
    m_react(1) = m_cpos_y.GetLagrangeMultiplier() * factor;
    m_react(2) = m_cpos_z.GetLagrangeMultiplier() * factor;

    m_react(3) = m_caxis_x.GetLagrangeMultiplier() * factor;
    m_react(4) = m_caxis_y.GetLagrangeMultiplier() * factor;
}

//==============================================================================

void ChLinkNodeHinge::ArchiveOut(ChArchiveOut& archive_out) {
    // TODO
}

//==============================================================================

void ChLinkNodeHinge::ArchiveIn(ChArchiveIn& archive_in) {
    // TODO
}

}  // namespace fea
}  // namespace chrono