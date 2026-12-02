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

#include "HardCylinderBoundaryCondition.hpp"
#include "NodeBasedCellPopulation.hpp"

template<unsigned DIM>
HardCylinderBoundaryCondition<DIM>::HardCylinderBoundaryCondition(AbstractCellPopulation<DIM>* pCellPopulation,
                                                              c_vector<double, DIM> centre,
                                                              double radius,
                                                              bool isInside)
    : AbstractCellPopulationBoundaryCondition<DIM>(pCellPopulation),
      mCentre(centre),
      mRadius(radius),
      mIsInside(isInside)
{
    assert(mRadius > 0.0);

    if (dynamic_cast<NodeBasedCellPopulation<DIM>*>(this->mpCellPopulation) == nullptr)
    {
        EXCEPTION("A NodeBasedCellPopulation must be used with this boundary condition object.");
    }
    if (DIM == 1)
    {
        EXCEPTION("This boundary condition is not implemented in 1D.");
    }
}

/**
 * @param rLocation a location
 * @param rCentre a point on the cylinder axis
 * @return the displacement of the location from the axis (perpendicular to z)
 */
template<unsigned DIM>
static c_vector<double, DIM> RadialDisplacement(const c_vector<double, DIM>& rLocation,
                                                const c_vector<double, DIM>& rCentre)
{
    c_vector<double, DIM> displacement = rLocation - rCentre;
    if constexpr (DIM == 3)
    {
        displacement[2] = 0.0;
    }
    return displacement;
}

template<unsigned DIM>
const c_vector<double, DIM>& HardCylinderBoundaryCondition<DIM>::rGetCentre() const
{
    return mCentre;
}

template<unsigned DIM>
double HardCylinderBoundaryCondition<DIM>::GetRadius() const
{
    return mRadius;
}

template<unsigned DIM>
bool HardCylinderBoundaryCondition<DIM>::GetIsInside() const
{
    return mIsInside;
}

template<unsigned DIM>
void HardCylinderBoundaryCondition<DIM>::ImposeBoundaryCondition(const std::map<Node<DIM>*, c_vector<double, DIM> >& rOldLocations)
{
    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = this->mpCellPopulation->Begin();
         cell_iter != this->mpCellPopulation->End();
         ++cell_iter)
    {
        c_vector<double,DIM> cell_location = this->mpCellPopulation->GetLocationOfCellCentre(*cell_iter);
        c_vector<double,DIM> radial = RadialDisplacement<DIM>(cell_location, mCentre);
        double radius = norm_2(radial);
        assert(radius != 0.0); // Can't project a point on the axis to anywhere sensible

        // If the cell is on the wrong side of the cylinder surface...
        if ((mIsInside && radius > mRadius) || (!mIsInside && radius < mRadius))
        {
            // ...move the cell radially back onto the surface, keeping its axial position
            c_vector<double, DIM> location_on_cylinder = cell_location + (mRadius/radius - 1.0)*radial;

            unsigned node_index = this->mpCellPopulation->GetLocationIndexUsingCell(*cell_iter);
            Node<DIM>* p_node = this->mpCellPopulation->GetNode(node_index);

            p_node->rGetModifiableLocation() = location_on_cylinder;
        }
    }
}

template<unsigned DIM>
bool HardCylinderBoundaryCondition<DIM>::VerifyBoundaryCondition()
{
    bool condition_satisfied = true;

    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = this->mpCellPopulation->Begin();
         cell_iter != this->mpCellPopulation->End();
         ++cell_iter)
    {
        c_vector<double,DIM> cell_location = this->mpCellPopulation->GetLocationOfCellCentre(*cell_iter);
        double radius = norm_2(RadialDisplacement<DIM>(cell_location, mCentre));

        // Allow a small tolerance for floating point error in the projection
        if ((mIsInside && radius > mRadius + 1e-10) || (!mIsInside && radius < mRadius - 1e-10))
        {
            condition_satisfied = false;
            break;
        }
    }
    return condition_satisfied;
}

template<unsigned DIM>
void HardCylinderBoundaryCondition<DIM>::OutputCellPopulationBoundaryConditionParameters(out_stream& rParamsFile)
{
    *rParamsFile << "\t\t\t<Centre>";
    for (unsigned index=0; index != DIM-1U; index++) // Note: inequality avoids testing index < 0U when DIM=1
    {
        *rParamsFile << mCentre[index] << ",";
    }
    *rParamsFile << mCentre[DIM-1] << "</Centre>\n";

    *rParamsFile << "\t\t\t<Radius>" << mRadius << "</Radius>\n";
    *rParamsFile << "\t\t\t<IsInside>" << mIsInside << "</IsInside>\n";

    // Call method on direct parent class
    AbstractCellPopulationBoundaryCondition<DIM>::OutputCellPopulationBoundaryConditionParameters(rParamsFile);
}

// Explicit instantiation
template class HardCylinderBoundaryCondition<1>;
template class HardCylinderBoundaryCondition<2>;
template class HardCylinderBoundaryCondition<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(HardCylinderBoundaryCondition)
