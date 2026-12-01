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

#include "CellDataChemotacticForce.hpp"

template<unsigned DIM>
CellDataChemotacticForce<DIM>::CellDataChemotacticForce()
    : AbstractForce<DIM>(),
      mChemotaxisCoefficient(1.0),
      mVariableName("concentration")
{
}

template<unsigned DIM>
void CellDataChemotacticForce<DIM>::SetChemotaxisCoefficient(double chemotaxisCoefficient)
{
    assert(chemotaxisCoefficient >= 0.0);
    mChemotaxisCoefficient = chemotaxisCoefficient;
}

template<unsigned DIM>
double CellDataChemotacticForce<DIM>::GetChemotaxisCoefficient() const
{
    return mChemotaxisCoefficient;
}

template<unsigned DIM>
void CellDataChemotacticForce<DIM>::SetVariableName(std::string variableName)
{
    mVariableName = variableName;
}

template<unsigned DIM>
std::string CellDataChemotacticForce<DIM>::GetVariableName() const
{
    return mVariableName;
}

template<unsigned DIM>
void CellDataChemotacticForce<DIM>::AddForceContribution(AbstractCellPopulation<DIM>& rCellPopulation)
{
    const std::string grad_names[3] = {mVariableName + "_grad_x",
                                       mVariableName + "_grad_y",
                                       mVariableName + "_grad_z"};

    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = rCellPopulation.Begin();
         cell_iter != rCellPopulation.End();
         ++cell_iter)
    {
        c_vector<double,DIM> gradient;
        for (unsigned j=0; j<DIM; j++)
        {
            gradient(j) = cell_iter->GetCellData()->GetItem(grad_names[j]);
        }

        // Move cells up the gradient: F = chi * grad(c)
        c_vector<double,DIM> force = mChemotaxisCoefficient * gradient;

        unsigned node_global_index = rCellPopulation.GetLocationIndexUsingCell(*cell_iter);
        rCellPopulation.GetNode(node_global_index)->AddAppliedForceContribution(force);
    }
}

template<unsigned DIM>
void CellDataChemotacticForce<DIM>::OutputForceParameters(out_stream& rParamsFile)
{
    *rParamsFile << "\t\t\t<ChemotaxisCoefficient>" << mChemotaxisCoefficient << "</ChemotaxisCoefficient>\n";
    *rParamsFile << "\t\t\t<VariableName>" << mVariableName << "</VariableName>\n";

    // Call method on direct parent class
    AbstractForce<DIM>::OutputForceParameters(rParamsFile);
}

// Explicit instantiation
template class CellDataChemotacticForce<1>;
template class CellDataChemotacticForce<2>;
template class CellDataChemotacticForce<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(CellDataChemotacticForce)
