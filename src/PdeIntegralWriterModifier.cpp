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

#include "PdeIntegralWriterModifier.hpp"

#include "Exception.hpp"
#include "ReplicatableVector.hpp"
#include "SimulationTime.hpp"

template<unsigned DIM>
PdeIntegralWriterModifier<DIM>::PdeIntegralWriterModifier()
    : AbstractCellBasedSimulationModifier<DIM,DIM>()
{
}

template<unsigned DIM>
PdeIntegralWriterModifier<DIM>::~PdeIntegralWriterModifier()
{
}

template<unsigned DIM>
void PdeIntegralWriterModifier<DIM>::AddPdeModifier(boost::shared_ptr<AbstractPdeModifier<DIM> > pPdeModifier)
{
    mPdeModifiers.push_back(pPdeModifier);
}

template<unsigned DIM>
void PdeIntegralWriterModifier<DIM>::AddCellDataTotal(const std::string& rName)
{
    mCellDataTotalNames.push_back(rName);
}

template<unsigned DIM>
double PdeIntegralWriterModifier<DIM>::IntegrateSolution(AbstractPdeModifier<DIM>& rPdeModifier)
{
    TetrahedralMesh<DIM,DIM>* p_mesh = rPdeModifier.GetFeMesh();
    Vec solution = rPdeModifier.GetSolution();
    if (p_mesh == nullptr || solution == nullptr)
    {
        EXCEPTION("PDE modifier has no FE mesh or solution to integrate; add PdeIntegralWriterModifier after the PDE modifiers");
    }
    ReplicatableVector solution_repl(solution);

    double integral = 0.0;
    for (typename TetrahedralMesh<DIM,DIM>::ElementIterator elem_iter = p_mesh->GetElementIteratorBegin();
         elem_iter != p_mesh->GetElementIteratorEnd();
         ++elem_iter)
    {
        c_matrix<double, DIM, DIM> jacobian;
        double determinant;
        elem_iter->CalculateJacobian(jacobian, determinant);
        double volume = elem_iter->GetVolume(determinant);

        // Exact for a linear function on a simplex: volume times mean nodal value
        double mean_value = 0.0;
        for (unsigned i=0; i<DIM+1; i++)
        {
            mean_value += solution_repl[elem_iter->GetNodeGlobalIndex(i)];
        }
        mean_value /= (DIM + 1);

        integral += volume*mean_value;
    }
    return integral;
}

template<unsigned DIM>
void PdeIntegralWriterModifier<DIM>::WriteData(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    *mpOutputFile << SimulationTime::Instance()->GetTime() << "\t" << rCellPopulation.GetNumRealCells();
    for (auto& p_modifier : mPdeModifiers)
    {
        *mpOutputFile << "\t" << IntegrateSolution(*p_modifier);
    }
    for (const std::string& r_name : mCellDataTotalNames)
    {
        double total = 0.0;
        for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = rCellPopulation.Begin();
             cell_iter != rCellPopulation.End();
             ++cell_iter)
        {
            if (cell_iter->GetCellData()->HasItem(r_name))
            {
                total += cell_iter->GetCellData()->GetItem(r_name);
            }
        }
        *mpOutputFile << "\t" << total;
    }
    *mpOutputFile << "\n";
    mpOutputFile->flush();
}

template<unsigned DIM>
void PdeIntegralWriterModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
    OutputFileHandler output_file_handler(outputDirectory + "/", false);
    mpOutputFile = output_file_handler.OpenOutputFile("pde_integrals.dat");
    mpOutputFile->precision(10);

    *mpOutputFile << "time\tnum_cells";
    for (auto& p_modifier : mPdeModifiers)
    {
        *mpOutputFile << "\tintegral_" << p_modifier->rGetDependentVariableName();
    }
    for (const std::string& r_name : mCellDataTotalNames)
    {
        *mpOutputFile << "\ttotal_" << r_name;
    }
    *mpOutputFile << "\n";

    WriteData(rCellPopulation);
}

template<unsigned DIM>
void PdeIntegralWriterModifier<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
}

template<unsigned DIM>
void PdeIntegralWriterModifier<DIM>::UpdateAtEndOfOutputTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    WriteData(rCellPopulation);
}

template<unsigned DIM>
void PdeIntegralWriterModifier<DIM>::UpdateAtEndOfSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    if (mpOutputFile)
    {
        mpOutputFile->close();
    }
}

template<unsigned DIM>
void PdeIntegralWriterModifier<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    AbstractCellBasedSimulationModifier<DIM,DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class PdeIntegralWriterModifier<1>;
template class PdeIntegralWriterModifier<2>;
template class PdeIntegralWriterModifier<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(PdeIntegralWriterModifier)
