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

#include "AngularWeightedCellInsertionModifier.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>

#include "AbstractCentreBasedCellPopulation.hpp"
#include "CellData.hpp"
#include "CellEdgeData.hpp"
#include "CellId.hpp"
#include "CellPropertyCollection.hpp"
#include "CellVecData.hpp"
#include "Exception.hpp"
#include "RandomNumberGenerator.hpp"
#include "SimulationTime.hpp"

template<unsigned DIM>
AngularWeightedCellInsertionModifier<DIM>::AngularWeightedCellInsertionModifier(boost::shared_ptr<AbstractBoundaryCondition<DIM> > pWeightFunction,
                                                                                double insertionRadius,
                                                                                double insertionRate)
    : AbstractCellBasedSimulationModifier<DIM,DIM>(),
      mpWeightFunction(pWeightFunction),
      mInsertionRadius(insertionRadius),
      mInsertionRate(insertionRate),
      mCentre(zero_vector<double>(DIM)),
      mMinimumSeparation(0.5),
      mNumAngularBins(720),
      mNumCellsInserted(0),
      mNumInsertionsSkipped(0)
{
    if (DIM < 2)
    {
        EXCEPTION("AngularWeightedCellInsertionModifier requires DIM >= 2");
    }
    if (insertionRadius <= 0.0 || insertionRate < 0.0)
    {
        EXCEPTION("Insertion radius must be positive and insertion rate non-negative");
    }
}

template<unsigned DIM>
AngularWeightedCellInsertionModifier<DIM>::~AngularWeightedCellInsertionModifier()
{
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::SetCentre(const c_vector<double, DIM>& rCentre)
{
    mCentre = rCentre;
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::SetMinimumSeparation(double minimumSeparation)
{
    mMinimumSeparation = minimumSeparation;
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::SetNumAngularBins(unsigned numAngularBins)
{
    if (numAngularBins == 0)
    {
        EXCEPTION("Number of angular bins must be positive");
    }
    mNumAngularBins = numAngularBins;
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::SetTemplateCell(CellPtr pTemplateCell)
{
    mpTemplateCell = pTemplateCell;
}

template<unsigned DIM>
unsigned AngularWeightedCellInsertionModifier<DIM>::GetNumCellsInserted() const
{
    return mNumCellsInserted;
}

template<unsigned DIM>
unsigned AngularWeightedCellInsertionModifier<DIM>::GetNumInsertionsSkipped() const
{
    return mNumInsertionsSkipped;
}

template<unsigned DIM>
c_vector<double, DIM> AngularWeightedCellInsertionModifier<DIM>::GetLocationOnCircle(double theta) const
{
    c_vector<double, DIM> location = mCentre;
    if constexpr (DIM >= 2)
    {
        location[0] += mInsertionRadius*cos(theta);
        location[1] += mInsertionRadius*sin(theta);
    }
    return location;
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::BuildCumulativeWeights()
{
    if (!mpWeightFunction)
    {
        EXCEPTION("No weight function has been supplied to AngularWeightedCellInsertionModifier");
    }

    mCumulativeWeights.assign(mNumAngularBins, 0.0);
    double bin_width = 2.0*M_PI/mNumAngularBins;
    double total = 0.0;
    for (unsigned i=0; i<mNumAngularBins; i++)
    {
        // Evaluate the weight at the bin midpoint
        double theta = -M_PI + (i + 0.5)*bin_width;
        ChastePoint<DIM> point(GetLocationOnCircle(theta));
        double weight = mpWeightFunction->GetValue(point);
        if (weight < 0.0)
        {
            EXCEPTION("Weight function must be non-negative on the insertion circle");
        }
        total += weight;
        mCumulativeWeights[i] = total;
    }
    if (total <= 0.0)
    {
        EXCEPTION("Weight function is zero everywhere on the insertion circle");
    }
    for (unsigned i=0; i<mNumAngularBins; i++)
    {
        mCumulativeWeights[i] /= total;
    }
    mCumulativeWeights.back() = 1.0;
}

template<unsigned DIM>
double AngularWeightedCellInsertionModifier<DIM>::SampleAngle() const
{
    assert(mCumulativeWeights.size() == mNumAngularBins);
    RandomNumberGenerator* p_gen = RandomNumberGenerator::Instance();

    // Inverse transform: pick a bin, then a uniform angle within it
    double u = p_gen->ranf();
    unsigned bin = std::upper_bound(mCumulativeWeights.begin(), mCumulativeWeights.end(), u) - mCumulativeWeights.begin();
    bin = std::min(bin, mNumAngularBins - 1);

    double bin_width = 2.0*M_PI/mNumAngularBins;
    return -M_PI + (bin + p_gen->ranf())*bin_width;
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
    if (dynamic_cast<AbstractCentreBasedCellPopulation<DIM>*>(&rCellPopulation) == nullptr)
    {
        EXCEPTION("AngularWeightedCellInsertionModifier requires a centre-based cell population");
    }
    BuildCumulativeWeights();
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    if (mCumulativeWeights.empty())
    {
        BuildCumulativeWeights();
    }

    // Draw the number of insertions this step from a Poisson distribution (Knuth's method)
    double mean = mInsertionRate*SimulationTime::Instance()->GetTimeStep();
    RandomNumberGenerator* p_gen = RandomNumberGenerator::Instance();
    unsigned num_insertions = 0;
    double threshold = exp(-mean);
    double product = p_gen->ranf();
    while (product > threshold)
    {
        num_insertions++;
        product *= p_gen->ranf();
    }

    for (unsigned i=0; i<num_insertions; i++)
    {
        if (InsertCell(rCellPopulation, GetLocationOnCircle(SampleAngle())))
        {
            mNumCellsInserted++;
        }
        else
        {
            mNumInsertionsSkipped++;
        }
    }
}

template<unsigned DIM>
bool AngularWeightedCellInsertionModifier<DIM>::InsertCell(AbstractCellPopulation<DIM,DIM>& rCellPopulation,
                                                           const c_vector<double, DIM>& rLocation)
{
    AbstractCentreBasedCellPopulation<DIM>* p_population = dynamic_cast<AbstractCentreBasedCellPopulation<DIM>*>(&rCellPopulation);
    if (p_population == nullptr)
    {
        EXCEPTION("AngularWeightedCellInsertionModifier requires a centre-based cell population");
    }
    // Find the nearest existing cell (to check the separation, and as a fallback template)
    CellPtr p_nearest_cell;
    double min_distance = DBL_MAX;
    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = rCellPopulation.Begin();
         cell_iter != rCellPopulation.End();
         ++cell_iter)
    {
        double distance = norm_2(rCellPopulation.GetLocationOfCellCentre(*cell_iter) - rLocation);
        if (distance < min_distance)
        {
            min_distance = distance;
            p_nearest_cell = *cell_iter;
        }
    }

    if (min_distance < mMinimumSeparation)
    {
        return false;
    }

    CellPtr p_template_cell = mpTemplateCell ? mpTemplateCell : p_nearest_cell;
    if (!p_template_cell)
    {
        EXCEPTION("AngularWeightedCellInsertionModifier needs a template cell (SetTemplateCell()) when the population is empty");
    }

    // Copy the template cell's properties, giving the new cell its own id and data objects
    CellPropertyCollection properties = p_template_cell->rGetCellPropertyCollection();
    properties.RemoveProperty<CellId>();

    boost::shared_ptr<CellData> p_cell_data = p_template_cell->GetCellData();
    properties.RemoveProperty(p_cell_data);
    properties.AddProperty(boost::shared_ptr<CellData>(new CellData(*p_cell_data)));

    boost::shared_ptr<CellEdgeData> p_cell_edge_data = p_template_cell->GetCellEdgeData();
    properties.RemoveProperty(p_cell_edge_data);
    properties.AddProperty(boost::shared_ptr<CellEdgeData>(new CellEdgeData(*p_cell_edge_data)));

    if (properties.HasPropertyType<CellVecData>())
    {
        boost::shared_ptr<CellVecData> p_cell_vec_data = p_template_cell->GetCellVecData();
        properties.RemoveProperty(p_cell_vec_data);
        properties.AddProperty(boost::shared_ptr<CellVecData>(new CellVecData(*p_cell_vec_data)));
    }

    CellPtr p_new_cell(new Cell(p_template_cell->GetMutationState(),
                                p_template_cell->GetCellCycleModel()->CreateCellCycleModel(),
                                p_template_cell->GetSrnModel()->CreateSrnModel(),
                                false,
                                properties));
    p_new_cell->InitialiseCellCycleModel();
    p_new_cell->InitialiseSrnModel();
    p_new_cell->SetBirthTime(SimulationTime::Instance()->GetTime());

    // Add a node at the requested location and associate the new cell with it
    unsigned new_index = p_population->AddNode(new Node<DIM>(0, rLocation, false));
    p_population->GetNode(new_index)->ClearAppliedForce();
    if (p_nearest_cell && p_template_cell == p_nearest_cell)
    {
        // Copy the radius of the template cell's node
        double radius = p_population->GetNodeCorrespondingToCell(p_template_cell)->GetRadius();
        p_population->GetNode(new_index)->SetRadius(radius);
    }
    rCellPopulation.rGetCells().push_back(p_new_cell);
    rCellPopulation.AddCellUsingLocationIndex(new_index, p_new_cell);

    return true;
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    *rParamsFile << "\t\t\t<InsertionRadius>" << mInsertionRadius << "</InsertionRadius>\n";
    *rParamsFile << "\t\t\t<InsertionRate>" << mInsertionRate << "</InsertionRate>\n";
    *rParamsFile << "\t\t\t<MinimumSeparation>" << mMinimumSeparation << "</MinimumSeparation>\n";
    *rParamsFile << "\t\t\t<NumAngularBins>" << mNumAngularBins << "</NumAngularBins>\n";

    // Call method on direct parent class
    AbstractCellBasedSimulationModifier<DIM,DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class AngularWeightedCellInsertionModifier<1>;
template class AngularWeightedCellInsertionModifier<2>;
template class AngularWeightedCellInsertionModifier<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(AngularWeightedCellInsertionModifier)
