#ifndef CHLINKNODEHINGE_H
#define CHLINKNODEHINGE_H

#include "chrono/physics/ChBodyFrame.h"
#include "chrono/physics/ChLinkBase.h"
#include "chrono/solver/ChConstraintTwoGeneric.h"
#include "chrono/solver/ChSystemDescriptor.h"
#include "chrono/fea/ChNodeFEAxyzrot.h"

namespace chrono {
namespace fea {

class ChApi ChLinkNodeHinge : public ChLinkBase {
  public:
    ChLinkNodeHinge();
    ChLinkNodeHinge(const ChLinkNodeHinge& other);
    ~ChLinkNodeHinge() {}

    virtual ChLinkNodeHinge* Clone() const override { return new ChLinkNodeHinge(*this); }

    virtual unsigned int GetNumAffectedCoords() override { return 7 + 7; }

    // 3 position constraints + 2 axis-alignment constraints.
    // Free DOF: rotation around hinge axis.
    virtual unsigned int GetNumConstraintsBilateral() override { return 5; }

    virtual int Initialize(std::shared_ptr<ChNodeFEAxyzrot> node,
                           std::shared_ptr<ChBodyFrame> body,
                           const ChFrame<>& frame_abs);

    std::shared_ptr<ChNodeFEAxyzrot> GetConstrainedNode() const { return m_node; }
    std::shared_ptr<ChBodyFrame> GetConstrainedBodyFrame() const { return m_body; }

    ChFrame<> GetFrameNodeAbs() const;
    ChFrame<> GetFrameBodyAbs() const;

    ChVector3d GetAxisAbs() const;

    double GetRelativeAngle() const;
    double GetRelativeAngVel() const;

    void SetRotStiffness(double k) { m_krot = k; }
    void SetRotDamping(double c) { m_crot = c; }
    void SetRestAngle(double a) { m_rest_angle = a; }

    double GetRotStiffness() const { return m_krot; }
    double GetRotDamping() const { return m_crot; }
    double GetRestAngle() const { return m_rest_angle; }

    virtual ChVectorDynamic<> GetConstraintViolation() const override;

    virtual void Update(double time, bool update_assets) override;

    virtual void IntStateGatherReactions(const unsigned int off_L, ChVectorDynamic<>& L) override;

    virtual void IntStateScatterReactions(const unsigned int off_L, const ChVectorDynamic<>& L) override;

    virtual void IntLoadResidual_CqL(const unsigned int off_L,
                                     ChVectorDynamic<>& R,
                                     const ChVectorDynamic<>& L,
                                     const double c) override;

    virtual void IntLoadConstraint_C(const unsigned int off_L,
                                     ChVectorDynamic<>& Qc,
                                     const double c,
                                     bool do_clamp,
                                     double recovery_clamp) override;

    virtual void IntLoadResidual_F(const unsigned int off, ChVectorDynamic<>& R, const double c) override;

    virtual void IntToDescriptor(const unsigned int off_v,
                                 const ChStateDelta& v,
                                 const ChVectorDynamic<>& R,
                                 const unsigned int off_L,
                                 const ChVectorDynamic<>& L,
                                 const ChVectorDynamic<>& Qc) override;

    virtual void IntFromDescriptor(const unsigned int off_v,
                                   ChStateDelta& v,
                                   const unsigned int off_L,
                                   ChVectorDynamic<>& L) override;

    virtual void InjectConstraints(ChSystemDescriptor& descriptor) override;

    virtual void ConstraintsBiReset() override;

    virtual void ConstraintsBiLoad_C(double factor = 1, double recovery_clamp = 0.1, bool do_clamp = false) override;

    virtual void ConstraintsBiLoad_Ct(double factor = 1) override;

    virtual void ConstraintsFbLoadForces(double factor = 1) override;

    virtual void LoadConstraintJacobians() override;

    virtual void ConstraintsFetch_react(double factor = 1) override;

    virtual void ArchiveOut(ChArchiveOut& archive_out) override;
    virtual void ArchiveIn(ChArchiveIn& archive_in) override;

  protected:
    std::shared_ptr<ChNodeFEAxyzrot> m_node;
    std::shared_ptr<ChBodyFrame> m_body;

    // Hinge frame expressed in node local coordinates.
    ChFrame<> m_frame_node;

    // Hinge frame expressed in body local coordinates.
    ChFrame<> m_frame_body;

    // Reactions:
    // 0,1,2 = position constraints
    // 3,4   = axis alignment constraints
    ChVectorN<double, 5> m_react;

    ChConstraintTwoGeneric m_cpos_x;
    ChConstraintTwoGeneric m_cpos_y;
    ChConstraintTwoGeneric m_cpos_z;
    ChConstraintTwoGeneric m_caxis_x;
    ChConstraintTwoGeneric m_caxis_y;

    double m_krot;
    double m_crot;
    double m_rest_angle;

    bool ComputeSpringTorque(ChVector3d& torque_node_loc,
                             ChVector3d& torque_body_loc,
                             double& angle,
                             double& omega,
                             double& torque_value) const;

    virtual ChFramed GetFrame1Abs() const override { return GetFrameNodeAbs(); }
    virtual ChFramed GetFrame2Abs() const override { return GetFrameBodyAbs(); }

    virtual ChWrenchd GetReaction1() const override { return {ChVector3d(m_react(0), m_react(1), m_react(2)), VNULL}; }

    virtual ChWrenchd GetReaction2() const override {
        return {ChVector3d(-m_react(0), -m_react(1), -m_react(2)), VNULL};
    }
};

}  // namespace fea
}  // namespace chrono

#endif