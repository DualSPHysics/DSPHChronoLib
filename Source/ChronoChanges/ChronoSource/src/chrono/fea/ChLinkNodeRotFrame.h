// =============================================================================
// PROJECT CHRONO - http://projectchrono.org
//
// Copyright (c) 2014 projectchrono.org
// All rights reserved.
// =============================================================================
// Author: Ivan Martinez Estevez
// =============================================================================

#ifndef CHLINKNODEROTFRAME_H
#define CHLINKNODEROTFRAME_H

#include "chrono/physics/ChBodyFrame.h"
#include "chrono/physics/ChLinkBase.h"
#include "chrono/solver/ChConstraintTwoGeneric.h"
#include "chrono/fea/ChNodeFEAxyzrot.h"

namespace chrono {
namespace fea {

/// Constraint between an FEA node of ChNodeFEAxyzrot type and a ChBodyFrame.
/// This behaves like ChLinkNodeFrame, but accepts ChNodeFEAxyzrot nodes.
/// Only the node position is constrained to the body frame attachment point.
/// No rotational constraint is imposed here.
class ChApi ChLinkNodeRotFrame : public ChLinkBase {
  public:
    ChLinkNodeRotFrame();
    ChLinkNodeRotFrame(const ChLinkNodeRotFrame& other);
    ~ChLinkNodeRotFrame() {}

    /// Virtual copy constructor.
    virtual ChLinkNodeRotFrame* Clone() const override { return new ChLinkNodeRotFrame(*this); }

    /// Affected coordinates: xyzrot node + ChBodyFrame.
    /// ChNodeFEAxyzrot has 7 position-level coordinates, ChBodyFrame has 7.
    virtual unsigned int GetNumAffectedCoords() override { return 7 + 7; }

    /// Only 3 scalar constraints: position X,Y,Z.
    virtual unsigned int GetNumConstraintsBilateral() override { return 3; }

    /// Initialize constraint between xyzrot node and body frame.
    /// The attachment position is the node position unless pos is provided.
    virtual int Initialize(std::shared_ptr<ChNodeFEAxyzrot> node,
                           std::shared_ptr<ChBodyFrame> body,
                           const ChVector3d* pos = 0);

    /// Get constraint violations.
    virtual ChVectorDynamic<> GetConstraintViolation() const override;

    /// Return the link frame, expressed in absolute coordinates.
    ChFrame<> GetFrameNodeAbs() const;

    /// Get connected xyzrot node.
    std::shared_ptr<fea::ChNodeFEAxyzrot> GetConstrainedNode() { return m_node; }

    /// Get connected body frame.
    std::shared_ptr<ChBodyFrame> GetConstrainedBodyFrame() { return m_body; }

    /// Get attachment position in body coordinates.
    const ChVector3d& GetAttachPosition() const { return m_csys.pos; }

    /// Get attachment reference in body coordinates.
    const ChCoordsys<>& GetAttachReference() const { return m_csys; }

    /// Set attachment position in body coordinates.
    void SetAttachPositionInBodyCoords(const ChVector3d& pos_loc) { m_csys.pos = pos_loc; }

    /// Set attachment position in absolute coordinates.
    void SetAttachPositionInAbsoluteCoords(const ChVector3d& pos_abs) {
        m_csys.pos = m_body->TransformPointParentToLocal(pos_abs);
    }

    /// Set attachment reference in body coordinates.
    void SetAttachReferenceInBodyCoords(const ChCoordsys<>& csys_loc) { m_csys = csys_loc; }

    /// Set attachment reference in absolute coordinates.
    void SetAttachReferenceInAbsoluteCoords(const ChCoordsys<>& csys_abs) {
        m_csys = m_body->GetCoordsys().TransformParentToLocal(csys_abs);
    }

    /// Reaction force on the node, expressed in link coordinates.
    ChVector3d GetReactionOnNode() const { return m_react; }

    /// Reaction force on the body, expressed in link coordinates.
    ChVector3d GetReactionOnBody() const { return -m_react; }

    virtual void Update(double time, bool update_assets) override;

    // State bookkeeping.
    virtual void IntStateGatherReactions(const unsigned int off_L, ChVectorDynamic<>& L) override;

    virtual void IntStateScatterReactions(const unsigned int off_L, const ChVectorDynamic<>& L) override;

    virtual void IntLoadResidual_CqL(const unsigned int off_L,
                                     ChVectorDynamic<>& R,
                                     const ChVectorDynamic<>& L,
                                     const double c) override;

    virtual void IntLoadConstraint_C(const unsigned int off,
                                     ChVectorDynamic<>& Qc,
                                     const double c,
                                     bool do_clamp,
                                     double recovery_clamp) override;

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

    // Solver interface.
    virtual void InjectConstraints(ChSystemDescriptor& descriptor) override;
    virtual void ConstraintsBiReset() override;
    virtual void ConstraintsBiLoad_C(double factor = 1, double recovery_clamp = 0.1, bool do_clamp = false) override;
    virtual void ConstraintsBiLoad_Ct(double factor = 1) override;
    virtual void LoadConstraintJacobians() override;
    virtual void ConstraintsFetch_react(double factor = 1) override;

    virtual void ArchiveOut(ChArchiveOut& archive_out) override;
    virtual void ArchiveIn(ChArchiveIn& archive_in) override;

  protected:
    ChVector3d m_react;

    ChConstraintTwoGeneric m_constraint1;
    ChConstraintTwoGeneric m_constraint2;
    ChConstraintTwoGeneric m_constraint3;

    std::shared_ptr<fea::ChNodeFEAxyzrot> m_node;
    std::shared_ptr<ChBodyFrame> m_body;

    /// Coordinate system attached to the body whose origin is constrained
    /// to coincide with the node position.
    ChCoordsys<> m_csys;

    virtual ChFramed GetFrame1Abs() const override { return GetFrameNodeAbs(); }

    virtual ChFramed GetFrame2Abs() const override { return ChFramed(); }

    virtual ChWrenchd GetReaction1() const override { return {GetReactionOnNode(), VNULL}; }

    virtual ChWrenchd GetReaction2() const override { return {GetReactionOnBody(), VNULL}; }
};

}  // namespace fea
}  // namespace chrono

#endif