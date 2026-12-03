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

#include "CellPdeUptakeModifier.hpp"

#include "ApoptoticCellProperty.hpp"
#include "Exception.hpp"
#include "ReplicatableVector.hpp"
#include "SimulationTime.hpp"

template<unsigned DIM>
CellPdeUptakeModifier<DIM>::CellPdeUptakeModifier(boost::shared_ptr<AbstractBoxDomainPdeModifier<DIM> > pPdeModifier,
                                                  std::string storedVariableName)
    : AbstractCellBasedSimulationModifier<DIM,DIM>(),
      mpPdeModifier(pPdeModifier),
      mStoredVariableName(storedVariableName)
{
}

template<unsigned DIM>
CellPdeUptakeModifier<DIM>::~CellPdeUptakeModifier()
{
}

template<unsigned DIM>
const std::string& CellPdeUptakeModifier<DIM>::rGetStoredVariableName() const
{
    return mStoredVariableName;
}

template<unsigned DIM>
void CellPdeUptakeModifier<DIM>::InitialiseMissingItems(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = rCellPopulation.Begin();
         cell_iter != rCellPopulation.End();
         ++cell_iter)
    {
        if (!cell_iter->GetCellData()->HasItem(mStoredVariableName))
        {
            cell_iter->GetCellData()->SetItem(mStoredVariableName, 0.0);
        }
    }
}

template<unsigned DIM>
void CellPdeUptakeModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
    if (!mpPdeModifier)
    {
        EXCEPTION("CellPdeUptakeModifier has no PDE modifier to track");
    }
    if (!boost::dynamic_pointer_cast<AveragedSourceParabolicPde<DIM> >(mpPdeModifier->GetPde()))
    {
        EXCEPTION("CellPdeUptakeModifier requires the PDE modifier to use an AveragedSourceParabolicPde");
    }
    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = rCellPopulation.Begin();
         cell_iter != rCellPopulation.End();
         ++cell_iter)
    {
        cell_iter->GetCellData()->SetItem(mStoredVariableName, 0.0);
    }
    mCellElementMap.clear();
}

template<unsigned DIM>
void CellPdeUptakeModifier<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    InitialiseMissingItems(rCellPopulation);

    TetrahedralMesh<DIM,DIM>* p_mesh = mpPdeModifier->GetFeMesh();
    Vec solution = mpPdeModifier->GetSolution();
    if (p_mesh == nullptr || solution == nullptr)
    {
        EXCEPTION("PDE modifier has no FE mesh or solution; is it set up?");
    }
    ReplicatableVector solution_repl(solution);

    boost::shared_ptr<AveragedSourceParabolicPde<DIM> > p_pde =
        boost::static_pointer_cast<AveragedSourceParabolicPde<DIM> >(mpPdeModifier->GetPde());
    double linear_coefficient = p_pde->GetLinearCoefficient();
    double constant_coefficient = p_pde->GetConstantCoefficient();
    bool scale_by_cell_volume = p_pde->GetScaleByCellVolume();

    double dt = SimulationTime::Instance()->GetTimeStep();

    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = rCellPopulation.Begin();
         cell_iter != rCellPopulation.End();
         ++cell_iter)
    {
        // Apoptotic cells do not contribute to the PDE source term
        if (cell_iter->template HasCellProperty<ApoptoticCellProperty>())
        {
            continue;
        }

        // Find the containing element, as the PDE modifier does
        const ChastePoint<DIM>& r_position = rCellPopulation.GetLocationOfCellCentre(*cell_iter);
        unsigned elem_index = p_mesh->GetContainingElementIndexWithInitialGuess(r_position, mCellElementMap[*cell_iter]);
        mCellElementMap[*cell_iter] = elem_index;

        // Mean of the nodal values on the element (= element average of the linear FE solution)
        Element<DIM,DIM>* p_element = p_mesh->GetElement(elem_index);
        double mean_u = 0.0;
        for (unsigned i=0; i<DIM+1; i++)
        {
            mean_u += solution_repl[p_element->GetNodeGlobalIndex(i)];
        }
        mean_u /= (DIM + 1);

        double weight = scale_by_cell_volume ? rCellPopulation.GetVolumeOfCell(*cell_iter) : 1.0;
        double uptake = -(linear_coefficient*mean_u + constant_coefficient)*weight*dt;

        double stored = cell_iter->GetCellData()->GetItem(mStoredVariableName);
        cell_iter->GetCellData()->SetItem(mStoredVariableName, stored + uptake);
    }

    // Forget cells that are no longer in the population
    for (auto it = mCellElementMap.begin(); it != mCellElementMap.end(); )
    {
        it = it->first->IsDead() ? mCellElementMap.erase(it) : std::next(it);
    }
}

template<unsigned DIM>
void CellPdeUptakeModifier<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    *rParamsFile << "\t\t\t<StoredVariableName>" << mStoredVariableName << "</StoredVariableName>\n";
    AbstractCellBasedSimulationModifier<DIM,DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class CellPdeUptakeModifier<1>;
template class CellPdeUptakeModifier<2>;
template class CellPdeUptakeModifier<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(CellPdeUptakeModifier)
