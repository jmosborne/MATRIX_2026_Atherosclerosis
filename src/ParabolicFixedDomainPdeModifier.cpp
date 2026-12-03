/*

Copyright (c) 2005-2026, University of Oxford.
All rights reserved.

University of Oxford means the Chancellor, Masters and Scholars of the
University of Oxford, having an administrative office at Wellington
Square, Oxford OX1 2JD, UK.

This file is part of Chaste.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice,
   this list of conditions and the following disclaimer.
 * Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.
 * Neither the name of the University of Oxford nor the names of its
   contributors may be used to endorse or promote products derived from this
   software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*/

#include "ParabolicFixedDomainPdeModifier.hpp"

#include <cfloat>

#include "Exception.hpp"
#include <set>

template<unsigned DIM>
ParabolicFixedDomainPdeModifier<DIM>::ParabolicFixedDomainPdeModifier(boost::shared_ptr<AbstractLinearPde<DIM,DIM> > pPde,
                                                                      boost::shared_ptr<AbstractBoundaryCondition<DIM> > pBoundaryCondition,
                                                                      TetrahedralMesh<DIM,DIM>* pFeMesh,
                                                                      Vec solution)
    : ParabolicBoxDomainPdeModifier<DIM>(pPde,
                                         pBoundaryCondition,
                                         false, // Dirichlet boundary condition
                                         boost::shared_ptr<ChasteCuboid<DIM> >(), // no box domain
                                         1.0,
                                         solution),
      mUseSeparateBoundaryConditions(false),
      mpInnerBoundaryCondition(pBoundaryCondition),
      mIsInnerNeumannBoundaryCondition(false),
      mpOuterBoundaryCondition(pBoundaryCondition),
      mIsOuterNeumannBoundaryCondition(false),
      mpEndBoundaryCondition(),
      mIsEndNeumannBoundaryCondition(true),
      mDomainCentre(zero_vector<double>(DIM)),
      mEmptyPopulationInitialCondition(0.0)
{
    if (pFeMesh != nullptr)
    {
        // Use the supplied mesh instead of generating a box mesh
        this->mpFeMesh = pFeMesh;
        this->mDeleteFeMesh = false; // the mesh is owned by the caller

        // Initialise the boundary nodes
        this->mIsDirichletBoundaryNode = std::vector<double>(this->mpFeMesh->GetNumNodes(), 0.0);
    }

    /*
     * With mSetBcsOnBoxBoundary left at its default (true), the inherited
     * ConstructBoundaryConditionsContainerHelper() imposes the Dirichlet condition
     * on every boundary node of mpFeMesh, i.e. on all boundaries of the supplied
     * mesh (e.g. the internal and external boundaries of an annulus). This may be
     * overridden per boundary using SetInnerBoundaryCondition() and
     * SetOuterBoundaryCondition().
     */
}

template<unsigned DIM>
void ParabolicFixedDomainPdeModifier<DIM>::SetInnerBoundaryCondition(boost::shared_ptr<AbstractBoundaryCondition<DIM> > pBoundaryCondition,
                                                                     bool isNeumannBoundaryCondition)
{
    mUseSeparateBoundaryConditions = true;
    mpInnerBoundaryCondition = pBoundaryCondition;
    mIsInnerNeumannBoundaryCondition = isNeumannBoundaryCondition;
}

template<unsigned DIM>
void ParabolicFixedDomainPdeModifier<DIM>::SetOuterBoundaryCondition(boost::shared_ptr<AbstractBoundaryCondition<DIM> > pBoundaryCondition,
                                                                     bool isNeumannBoundaryCondition)
{
    mUseSeparateBoundaryConditions = true;
    mpOuterBoundaryCondition = pBoundaryCondition;
    mIsOuterNeumannBoundaryCondition = isNeumannBoundaryCondition;
}

template<unsigned DIM>
void ParabolicFixedDomainPdeModifier<DIM>::SetEndBoundaryCondition(boost::shared_ptr<AbstractBoundaryCondition<DIM> > pBoundaryCondition,
                                                                   bool isNeumannBoundaryCondition)
{
    mpEndBoundaryCondition = pBoundaryCondition;
    mIsEndNeumannBoundaryCondition = isNeumannBoundaryCondition;
}

template<unsigned DIM>
double ParabolicFixedDomainPdeModifier<DIM>::GetRadialDistance(const c_vector<double, DIM>& rLocation) const
{
    c_vector<double, DIM> displacement = rLocation - mDomainCentre;
    if constexpr (DIM == 3)
    {
        displacement[2] = 0.0; // distance from the axis (parallel to z)
    }
    return norm_2(displacement);
}

template<unsigned DIM>
void ParabolicFixedDomainPdeModifier<DIM>::ClassifyBoundary(double& rMinZ, double& rMaxZ, double& rThresholdRadius,
                                                            std::set<unsigned>& rLateralNodes) const
{
    /*
     * In 3D, end-cap boundary elements are those whose nodes all lie in the plane
     * of minimum, or all in the plane of maximum, z of the boundary.
     */
    rMinZ = DBL_MAX;
    rMaxZ = -DBL_MAX;
    if constexpr (DIM == 3)
    {
        for (auto node_iter = this->mpFeMesh->GetBoundaryNodeIteratorBegin();
             node_iter != this->mpFeMesh->GetBoundaryNodeIteratorEnd();
             ++node_iter)
        {
            rMinZ = std::min(rMinZ, (*node_iter)->rGetLocation()[DIM-1]);
            rMaxZ = std::max(rMaxZ, (*node_iter)->rGetLocation()[DIM-1]);
        }
    }

    // Nodes on the inner/outer (lateral) surfaces, i.e. on any non-end boundary element
    rLateralNodes.clear();
    for (auto elem_iter = this->mpFeMesh->GetBoundaryElementIteratorBegin();
         elem_iter != this->mpFeMesh->GetBoundaryElementIteratorEnd();
         ++elem_iter)
    {
        if (!IsEndBoundaryElement(*elem_iter, rMinZ, rMaxZ))
        {
            for (unsigned i=0; i<(*elem_iter)->GetNumNodes(); i++)
            {
                rLateralNodes.insert((*elem_iter)->GetNodeGlobalIndex(i));
            }
        }
    }

    /*
     * Classify the lateral boundary as inner/outer by radial distance from the
     * domain centre, split at the mid-radius of the lateral boundary nodes.
     */
    double min_radius = DBL_MAX;
    double max_radius = 0.0;
    for (auto node_iter = this->mpFeMesh->GetBoundaryNodeIteratorBegin();
         node_iter != this->mpFeMesh->GetBoundaryNodeIteratorEnd();
         ++node_iter)
    {
        if (rLateralNodes.count((*node_iter)->GetIndex()) > 0)
        {
            double radius = GetRadialDistance((*node_iter)->rGetLocation());
            min_radius = std::min(min_radius, radius);
            max_radius = std::max(max_radius, radius);
        }
    }
    rThresholdRadius = 0.5*(min_radius + max_radius);
}

template<unsigned DIM>
bool ParabolicFixedDomainPdeModifier<DIM>::IsEndBoundaryElement(const BoundaryElement<DIM-1,DIM>* pElement,
                                                                double minZ, double maxZ) const
{
    if constexpr (DIM != 3)
    {
        return false;
    }
    const double z_tolerance = 1e-8*std::max(1.0, maxZ - minZ);
    bool all_at_min = true;
    bool all_at_max = true;
    for (unsigned i=0; i<pElement->GetNumNodes(); i++)
    {
        double z = pElement->GetNode(i)->rGetLocation()[DIM-1];
        all_at_min = all_at_min && (fabs(z - minZ) < z_tolerance);
        all_at_max = all_at_max && (fabs(z - maxZ) < z_tolerance);
    }
    return all_at_min || all_at_max;
}

template<unsigned DIM>
bool ParabolicFixedDomainPdeModifier<DIM>::IsInnerLateralBoundaryElement(const BoundaryElement<DIM-1,DIM>* pElement,
                                                                         double thresholdRadius) const
{
    // Classify the boundary element by the mean radial distance of its nodes
    double mean_radius = 0.0;
    for (unsigned i=0; i<pElement->GetNumNodes(); i++)
    {
        mean_radius += GetRadialDistance(pElement->GetNode(i)->rGetLocation());
    }
    mean_radius /= pElement->GetNumNodes();
    return (mean_radius < thresholdRadius);
}

template<unsigned DIM>
std::vector<BoundaryElement<DIM-1,DIM>*> ParabolicFixedDomainPdeModifier<DIM>::GetInnerBoundaryElements() const
{
    if (this->mpFeMesh == nullptr)
    {
        EXCEPTION("ParabolicFixedDomainPdeModifier has no FE mesh");
    }
    double min_z;
    double max_z;
    double threshold_radius;
    std::set<unsigned> lateral_nodes;
    ClassifyBoundary(min_z, max_z, threshold_radius, lateral_nodes);

    std::vector<BoundaryElement<DIM-1,DIM>*> inner_elements;
    for (auto elem_iter = this->mpFeMesh->GetBoundaryElementIteratorBegin();
         elem_iter != this->mpFeMesh->GetBoundaryElementIteratorEnd();
         ++elem_iter)
    {
        if (!IsEndBoundaryElement(*elem_iter, min_z, max_z)
            && IsInnerLateralBoundaryElement(*elem_iter, threshold_radius))
        {
            inner_elements.push_back(*elem_iter);
        }
    }
    return inner_elements;
}

template<unsigned DIM>
void ParabolicFixedDomainPdeModifier<DIM>::SetDomainCentre(const c_vector<double, DIM>& rDomainCentre)
{
    mDomainCentre = rDomainCentre;
}

template<unsigned DIM>
void ParabolicFixedDomainPdeModifier<DIM>::SetEmptyPopulationInitialCondition(double initialCondition)
{
    mEmptyPopulationInitialCondition = initialCondition;
}

template<unsigned DIM>
void ParabolicFixedDomainPdeModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
    if (rCellPopulation.GetNumRealCells() > 0)
    {
        ParabolicBoxDomainPdeModifier<DIM>::SetupSolve(rCellPopulation, outputDirectory);
        return;
    }

    /*
     * The parent class reads the initial condition from the first cell, so cannot
     * cope with an empty population. Instead use a uniform initial condition.
     * (There are no cell locations to store for SetMoveSolutionWithCells, which
     * is not supported by this class anyway.)
     */
    AbstractBoxDomainPdeModifier<DIM>::SetupSolve(rCellPopulation, outputDirectory);

    if (this->mSolution)
    {
        PetscTools::Destroy(this->mSolution);
    }
    this->mSolution = PetscTools::CreateAndSetVec(this->mpFeMesh->GetNumNodes(), mEmptyPopulationInitialCondition);

    // Output the initial conditions on FeMesh
    this->UpdateAtEndOfOutputTimeStep(rCellPopulation);
}

template<unsigned DIM>
const c_vector<double, DIM>& ParabolicFixedDomainPdeModifier<DIM>::rGetDomainCentre() const
{
    return mDomainCentre;
}

template<unsigned DIM>
std::shared_ptr<BoundaryConditionsContainer<DIM,DIM,1> > ParabolicFixedDomainPdeModifier<DIM>::ConstructBoundaryConditionsContainer(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    if (!mUseSeparateBoundaryConditions)
    {
        // Default behaviour: Dirichlet condition on all boundary nodes
        return ParabolicBoxDomainPdeModifier<DIM>::ConstructBoundaryConditionsContainer(rCellPopulation);
    }

    std::shared_ptr<BoundaryConditionsContainer<DIM,DIM,1> > p_bcc(new BoundaryConditionsContainer<DIM,DIM,1>(false));

    double min_z;
    double max_z;
    double threshold_radius;
    std::set<unsigned> lateral_nodes;
    ClassifyBoundary(min_z, max_z, threshold_radius, lateral_nodes);

    // Impose any Dirichlet conditions on boundary nodes
    for (auto node_iter = this->mpFeMesh->GetBoundaryNodeIteratorBegin();
         node_iter != this->mpFeMesh->GetBoundaryNodeIteratorEnd();
         ++node_iter)
    {
        boost::shared_ptr<AbstractBoundaryCondition<DIM> > p_bc;
        bool is_neumann;
        if (lateral_nodes.count((*node_iter)->GetIndex()) > 0)
        {
            bool is_inner = (GetRadialDistance((*node_iter)->rGetLocation()) < threshold_radius);
            is_neumann = is_inner ? mIsInnerNeumannBoundaryCondition : mIsOuterNeumannBoundaryCondition;
            p_bc = is_inner ? mpInnerBoundaryCondition : mpOuterBoundaryCondition;
        }
        else // interior of an end cap
        {
            is_neumann = mIsEndNeumannBoundaryCondition;
            p_bc = mpEndBoundaryCondition;
        }

        if (!is_neumann && p_bc)
        {
            p_bcc->AddDirichletBoundaryCondition(*node_iter, p_bc.get());
            this->mIsDirichletBoundaryNode[(*node_iter)->GetIndex()] = 1.0;
        }
    }

    // Impose any Neumann conditions on boundary elements (no condition means zero flux)
    for (auto elem_iter = this->mpFeMesh->GetBoundaryElementIteratorBegin();
         elem_iter != this->mpFeMesh->GetBoundaryElementIteratorEnd();
         ++elem_iter)
    {
        boost::shared_ptr<AbstractBoundaryCondition<DIM> > p_bc;
        bool is_neumann;
        if (IsEndBoundaryElement(*elem_iter, min_z, max_z))
        {
            is_neumann = mIsEndNeumannBoundaryCondition;
            p_bc = mpEndBoundaryCondition;
        }
        else
        {
            bool is_inner = IsInnerLateralBoundaryElement(*elem_iter, threshold_radius);

            is_neumann = is_inner ? mIsInnerNeumannBoundaryCondition : mIsOuterNeumannBoundaryCondition;
            p_bc = is_inner ? mpInnerBoundaryCondition : mpOuterBoundaryCondition;
        }

        if (is_neumann && p_bc)
        {
            p_bcc->AddNeumannBoundaryCondition(*elem_iter, p_bc.get());
        }
    }

    return p_bcc;
}

template<unsigned DIM>
void ParabolicFixedDomainPdeModifier<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    *rParamsFile << "\t\t\t<UseSeparateBoundaryConditions>" << mUseSeparateBoundaryConditions << "</UseSeparateBoundaryConditions>\n";
    if (mUseSeparateBoundaryConditions)
    {
        *rParamsFile << "\t\t\t<IsInnerNeumannBoundaryCondition>" << mIsInnerNeumannBoundaryCondition << "</IsInnerNeumannBoundaryCondition>\n";
        *rParamsFile << "\t\t\t<IsOuterNeumannBoundaryCondition>" << mIsOuterNeumannBoundaryCondition << "</IsOuterNeumannBoundaryCondition>\n";
    }
    *rParamsFile << "\t\t\t<EmptyPopulationInitialCondition>" << mEmptyPopulationInitialCondition << "</EmptyPopulationInitialCondition>\n";

    // Call method on direct parent class
    ParabolicBoxDomainPdeModifier<DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class ParabolicFixedDomainPdeModifier<1>;
template class ParabolicFixedDomainPdeModifier<2>;
template class ParabolicFixedDomainPdeModifier<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(ParabolicFixedDomainPdeModifier)
