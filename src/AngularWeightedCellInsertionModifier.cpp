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
#include "ReplicatableVector.hpp"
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
      mUseAxialRange(false),
      mMinZ(0.0),
      mMaxZ(0.0),
      mNumAxialBins(1),
      mInsertionRatePerUnitIntegral(0.0),
      mLastBoundaryIntegral(0.0),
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
void AngularWeightedCellInsertionModifier<DIM>::SetAxialRange(double minZ, double maxZ, unsigned numAxialBins)
{
    if (DIM != 3)
    {
        EXCEPTION("SetAxialRange() is only valid in 3D");
    }
    if (maxZ < minZ || numAxialBins == 0)
    {
        EXCEPTION("Axial range must have maxZ >= minZ and a positive number of bins");
    }
    mUseAxialRange = true;
    mMinZ = minZ;
    mMaxZ = maxZ;
    mNumAxialBins = numAxialBins;
    mCumulativeWeights.clear();
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::SetPdeWeighting(boost::shared_ptr<ParabolicFixedDomainPdeModifier<DIM> > pPdeModifier,
                                                                double insertionRatePerUnitIntegral)
{
    if (!pPdeModifier || insertionRatePerUnitIntegral < 0.0)
    {
        EXCEPTION("SetPdeWeighting() needs a PDE modifier and a non-negative insertion rate");
    }
    mpPdeModifier = pPdeModifier;
    mInsertionRatePerUnitIntegral = insertionRatePerUnitIntegral;
    mInnerBoundaryElements.clear();
}

template<unsigned DIM>
double AngularWeightedCellInsertionModifier<DIM>::GetLastBoundaryIntegral() const
{
    return mLastBoundaryIntegral;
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
c_vector<double, DIM> AngularWeightedCellInsertionModifier<DIM>::GetLocationOnSurface(double theta, double z) const
{
    c_vector<double, DIM> location = mCentre;
    if constexpr (DIM >= 2)
    {
        location[0] += mInsertionRadius*cos(theta);
        location[1] += mInsertionRadius*sin(theta);
    }
    if constexpr (DIM == 3)
    {
        if (mUseAxialRange)
        {
            location[2] = z;
        }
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

    // Bins are indexed by axial_bin*mNumAngularBins + angular_bin; all have equal area
    unsigned num_bins = mNumAngularBins*mNumAxialBins;
    mCumulativeWeights.assign(num_bins, 0.0);
    double angular_bin_width = 2.0*M_PI/mNumAngularBins;
    double axial_bin_width = (mMaxZ - mMinZ)/mNumAxialBins;
    double total = 0.0;
    for (unsigned k=0; k<mNumAxialBins; k++)
    {
        double z = mMinZ + (k + 0.5)*axial_bin_width;
        for (unsigned i=0; i<mNumAngularBins; i++)
        {
            // Evaluate the weight at the bin midpoint
            double theta = -M_PI + (i + 0.5)*angular_bin_width;
            ChastePoint<DIM> point(GetLocationOnSurface(theta, z));
            double weight = mpWeightFunction->GetValue(point);
            if (weight < 0.0)
            {
                EXCEPTION("Weight function must be non-negative on the insertion surface");
            }
            total += weight;
            mCumulativeWeights[k*mNumAngularBins + i] = total;
        }
    }
    if (total <= 0.0)
    {
        EXCEPTION("Weight function is zero everywhere on the insertion surface");
    }
    for (double& r_weight : mCumulativeWeights)
    {
        r_weight /= total;
    }
    mCumulativeWeights.back() = 1.0;
}

template<unsigned DIM>
c_vector<double, DIM> AngularWeightedCellInsertionModifier<DIM>::SampleLocation() const
{
    unsigned num_bins = mNumAngularBins*mNumAxialBins;
    assert(mCumulativeWeights.size() == num_bins);
    RandomNumberGenerator* p_gen = RandomNumberGenerator::Instance();

    // Inverse transform: pick a bin, then a uniform position within it
    double u = p_gen->ranf();
    unsigned bin = std::upper_bound(mCumulativeWeights.begin(), mCumulativeWeights.end(), u) - mCumulativeWeights.begin();
    bin = std::min(bin, num_bins - 1);
    unsigned angular_bin = bin % mNumAngularBins;
    unsigned axial_bin = bin / mNumAngularBins;

    double theta = -M_PI + (angular_bin + p_gen->ranf())*2.0*M_PI/mNumAngularBins;
    double z = 0.0;
    if (mUseAxialRange)
    {
        z = mMinZ + (axial_bin + p_gen->ranf())*(mMaxZ - mMinZ)/mNumAxialBins;
    }
    return GetLocationOnSurface(theta, z);
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
    if (dynamic_cast<AbstractCentreBasedCellPopulation<DIM>*>(&rCellPopulation) == nullptr)
    {
        EXCEPTION("AngularWeightedCellInsertionModifier requires a centre-based cell population");
    }
    if (!mpPdeModifier)
    {
        BuildCumulativeWeights();
    }
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    if (mpPdeModifier)
    {
        InsertCellsUsingPde(rCellPopulation);
        return;
    }

    if (mCumulativeWeights.empty())
    {
        BuildCumulativeWeights();
    }

    unsigned num_insertions = DrawPoisson(mInsertionRate*SimulationTime::Instance()->GetTimeStep());
    std::vector<c_vector<double, DIM> > locations;
    for (unsigned i=0; i<num_insertions; i++)
    {
        locations.push_back(SampleLocation());
    }
    InsertCellsAt(rCellPopulation, locations);
}

template<unsigned DIM>
unsigned AngularWeightedCellInsertionModifier<DIM>::DrawPoisson(double mean)
{
    // Knuth's method
    RandomNumberGenerator* p_gen = RandomNumberGenerator::Instance();
    unsigned num = 0;
    double threshold = exp(-mean);
    double product = p_gen->ranf();
    while (product > threshold)
    {
        num++;
        product *= p_gen->ranf();
    }
    return num;
}

template<unsigned DIM>
void AngularWeightedCellInsertionModifier<DIM>::InsertCellsAt(AbstractCellPopulation<DIM,DIM>& rCellPopulation,
                                                              const std::vector<c_vector<double, DIM> >& rLocations)
{
    for (const c_vector<double, DIM>& r_location : rLocations)
    {
        if (InsertCell(rCellPopulation, r_location))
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
void AngularWeightedCellInsertionModifier<DIM>::InsertCellsUsingPde(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    if (mInnerBoundaryElements.empty())
    {
        mInnerBoundaryElements = mpPdeModifier->GetInnerBoundaryElements();
        if (mInnerBoundaryElements.empty())
        {
            EXCEPTION("The PDE's FE mesh has no inner boundary elements");
        }
    }
    Vec solution = mpPdeModifier->GetSolution();
    if (solution == nullptr)
    {
        EXCEPTION("The PDE modifier has no solution; is it set up?");
    }
    ReplicatableVector solution_repl(solution);

    // Integral of the (non-negative part of the) linear FE solution over each inner boundary element
    const unsigned num_elements = mInnerBoundaryElements.size();
    std::vector<double> cumulative_integrals(num_elements);
    double total = 0.0;
    for (unsigned e=0; e<num_elements; e++)
    {
        BoundaryElement<DIM-1,DIM>* p_element = mInnerBoundaryElements[e];
        c_vector<double, DIM> direction;
        double determinant;
        p_element->CalculateWeightedDirection(direction, determinant);
        double measure = determinant/((DIM == 3) ? 2.0 : 1.0); // length (2D) or area (3D)

        double mean_u = 0.0;
        for (unsigned i=0; i<p_element->GetNumNodes(); i++)
        {
            mean_u += std::max(0.0, solution_repl[p_element->GetNodeGlobalIndex(i)]);
        }
        mean_u /= p_element->GetNumNodes();

        total += measure*mean_u;
        cumulative_integrals[e] = total;
    }
    mLastBoundaryIntegral = total;
    if (total <= 0.0)
    {
        return;
    }

    unsigned num_insertions = DrawPoisson(mInsertionRatePerUnitIntegral*total*SimulationTime::Instance()->GetTimeStep());
    RandomNumberGenerator* p_gen = RandomNumberGenerator::Instance();
    std::vector<c_vector<double, DIM> > locations;
    for (unsigned n=0; n<num_insertions; n++)
    {
        // Choose an element with probability proportional to its integral of u
        double target = p_gen->ranf()*total;
        unsigned e = std::upper_bound(cumulative_integrals.begin(), cumulative_integrals.end(), target) - cumulative_integrals.begin();
        e = std::min(e, num_elements - 1);
        BoundaryElement<DIM-1,DIM>* p_element = mInnerBoundaryElements[e];
        const unsigned num_nodes = p_element->GetNumNodes();

        std::vector<double> nodal_u(num_nodes);
        double max_u = 0.0;
        for (unsigned i=0; i<num_nodes; i++)
        {
            nodal_u[i] = std::max(0.0, solution_repl[p_element->GetNodeGlobalIndex(i)]);
            max_u = std::max(max_u, nodal_u[i]);
        }

        /*
         * Choose a point within the element with density proportional to u, by
         * rejection sampling: draw uniformly distributed barycentric coordinates
         * (spacings of sorted uniforms) and accept with probability u/max(u).
         */
        std::vector<double> barycentric(num_nodes);
        while (true)
        {
            std::vector<double> cuts(num_nodes - 1);
            for (double& r_cut : cuts)
            {
                r_cut = p_gen->ranf();
            }
            std::sort(cuts.begin(), cuts.end());
            double previous = 0.0;
            for (unsigned i=0; i<num_nodes - 1; i++)
            {
                barycentric[i] = cuts[i] - previous;
                previous = cuts[i];
            }
            barycentric[num_nodes - 1] = 1.0 - previous;

            double u = 0.0;
            for (unsigned i=0; i<num_nodes; i++)
            {
                u += barycentric[i]*nodal_u[i];
            }
            if (p_gen->ranf()*max_u <= u)
            {
                break;
            }
        }
        c_vector<double, DIM> point = zero_vector<double>(DIM);
        for (unsigned i=0; i<num_nodes; i++)
        {
            point += barycentric[i]*p_element->GetNode(i)->rGetLocation();
        }

        // Move the point radially onto the insertion circle (or cylinder)
        if constexpr (DIM >= 2)
        {
            double theta = atan2(point[1] - mCentre[1], point[0] - mCentre[0]);
            c_vector<double, DIM> location = GetLocationOnSurface(theta, 0.0);
            if constexpr (DIM == 3)
            {
                location[2] = point[2];
            }
            locations.push_back(location);
        }
    }
    InsertCellsAt(rCellPopulation, locations);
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
    *rParamsFile << "\t\t\t<UsePdeWeighting>" << bool(mpPdeModifier) << "</UsePdeWeighting>\n";
    if (mpPdeModifier)
    {
        *rParamsFile << "\t\t\t<InsertionRatePerUnitIntegral>" << mInsertionRatePerUnitIntegral << "</InsertionRatePerUnitIntegral>\n";
    }
    *rParamsFile << "\t\t\t<MinimumSeparation>" << mMinimumSeparation << "</MinimumSeparation>\n";
    *rParamsFile << "\t\t\t<NumAngularBins>" << mNumAngularBins << "</NumAngularBins>\n";
    *rParamsFile << "\t\t\t<UseAxialRange>" << mUseAxialRange << "</UseAxialRange>\n";
    if (mUseAxialRange)
    {
        *rParamsFile << "\t\t\t<MinZ>" << mMinZ << "</MinZ>\n";
        *rParamsFile << "\t\t\t<MaxZ>" << mMaxZ << "</MaxZ>\n";
        *rParamsFile << "\t\t\t<NumAxialBins>" << mNumAxialBins << "</NumAxialBins>\n";
    }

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
