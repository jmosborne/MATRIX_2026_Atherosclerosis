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

#ifndef ANGULARWEIGHTEDCELLINSERTIONMODIFIER_HPP_
#define ANGULARWEIGHTEDCELLINSERTIONMODIFIER_HPP_

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>
#include <boost/serialization/vector.hpp>

#include "AbstractCellBasedSimulationModifier.hpp"
#include "AbstractBoundaryCondition.hpp"
#include "ParabolicFixedDomainPdeModifier.hpp"

/**
 * A modifier that inserts new cells on a circle (e.g. the inner boundary of an
 * annular domain), at angular positions drawn from a distribution proportional
 * to a non-negative weight function of the polar angle theta.
 *
 * In 3D, if SetAxialRange() is called, cells are instead inserted on the surface
 * of a cylinder (axis parallel to z through the centre), at positions (theta, z)
 * with z in the given range, drawn from a distribution proportional to the weight
 * function over that surface. Otherwise cells are inserted on the circle in the
 * plane z = centre z.
 *
 * The weight function is supplied as an AbstractBoundaryCondition, evaluated at
 * the point centre + radius*(cos(theta), sin(theta)) (in the x-y plane, plus the
 * axial offset in 3D). This
 * means the same object used as a PDE boundary condition (for example a
 * GaussianAngularBoundaryCondition) can be reused here, so that cells enter
 * where the boundary concentration is highest.
 *
 * At the end of each time step, the number of insertions is drawn from a Poisson
 * distribution with mean (insertion rate)*dt. For each insertion an angle (and
 * axial position) is drawn by inverse-transform sampling of the weight function
 * tabulated on a fine grid in [-pi, pi) (times the axial range). If an existing cell lies within the minimum separation of the
 * proposed location, that insertion is skipped (this avoids singular repulsion
 * forces).
 *
 * Alternatively, if SetPdeWeighting() is called, insertion is driven by the
 * solution u of a PDE (e.g. a chemoattractant) on the inner boundary of its FE
 * mesh, instead of by the weight function and fixed rate:
 *  - the number of insertions in each time step is drawn from a Poisson
 *    distribution with mean k*I*dt, where I is the integral of u over the inner
 *    boundary (around the inner circle in 2D, over the inner surface in 3D) and
 *    k is the insertion rate per unit integral. For small k*I*dt this is the
 *    probability of inserting one cell in the step;
 *  - each insertion position is drawn from the distribution proportional to u on
 *    the inner boundary (a boundary element is chosen with probability
 *    proportional to its integral of u, then a point within it with density
 *    proportional to u), and then moved radially onto the insertion circle (or
 *    cylinder, keeping its z coordinate).
 * The integral is computed exactly for the piecewise-linear FE solution; negative
 * nodal values are treated as zero. The solution used is the one from the end of
 * the previous time step, as this modifier should be added before the PDE modifiers.
 *
 * Each new cell is a copy of a template cell: same mutation state, proliferative
 * type, cell properties, cell data and type of cell-cycle/SRN model, with its
 * birth time set to the current time. The template is the cell supplied via
 * SetTemplateCell() if one has been given (which allows the population to start
 * empty), and otherwise the existing cell nearest to the insertion point.
 *
 * Only centre-based populations (e.g. NodeBasedCellPopulation) are supported.
 * Add this modifier *before* any PDE modifier so that inserted cells are
 * assigned PDE values in the same step.
 *
 * Archiving does not restore the weight function or template cell; these must
 * be re-supplied on load.
 */
template<unsigned DIM>
class AngularWeightedCellInsertionModifier : public AbstractCellBasedSimulationModifier<DIM,DIM>
{
private:

    /** Weight function of position, evaluated on the insertion circle. */
    boost::shared_ptr<AbstractBoundaryCondition<DIM> > mpWeightFunction;

    /** Radius of the circle on which cells are inserted. */
    double mInsertionRadius;

    /** Expected number of cells inserted per unit time. */
    double mInsertionRate;

    /** Centre of the insertion circle (defaults to the origin). */
    c_vector<double, DIM> mCentre;

    /** Insertions are skipped if an existing cell is closer than this (default 0.5). */
    double mMinimumSeparation;

    /** Number of angular bins used to tabulate the weight function (default 720). */
    unsigned mNumAngularBins;

    /** Whether cells are inserted over an axial range in 3D (set by SetAxialRange()). */
    bool mUseAxialRange;

    /** Minimum axial (z) coordinate of insertion, if mUseAxialRange. */
    double mMinZ;

    /** Maximum axial (z) coordinate of insertion, if mUseAxialRange. */
    double mMaxZ;

    /** Number of axial bins used to tabulate the weight function (1 unless mUseAxialRange). */
    unsigned mNumAxialBins;

    /** Normalised cumulative weights over the (axial, angular) bins (built in SetupSolve()). */
    std::vector<double> mCumulativeWeights;

    /** PDE modifier whose solution on the inner boundary drives insertion, if SetPdeWeighting() has been called. */
    boost::shared_ptr<ParabolicFixedDomainPdeModifier<DIM> > mpPdeModifier;

    /** Expected number of insertions per unit time per unit integral of the PDE solution over the inner boundary. */
    double mInsertionRatePerUnitIntegral;

    /** The inner boundary elements of the PDE's FE mesh (cached on first use). */
    std::vector<BoundaryElement<DIM-1,DIM>*> mInnerBoundaryElements;

    /** Integral of the PDE solution over the inner boundary at the last insertion step. */
    double mLastBoundaryIntegral;

    /** Optional template cell copied to make new cells (need not be in the population). */
    CellPtr mpTemplateCell;

    /** Number of cells inserted so far. */
    unsigned mNumCellsInserted;

    /** Number of insertions skipped due to the minimum separation criterion. */
    unsigned mNumInsertionsSkipped;

    /** Needed for serialization. */
    friend class boost::serialization::access;
    /**
     * Boost Serialization method for archiving/checkpointing.
     *
     * @param archive  The boost archive.
     * @param version  The current version of this class.
     */
    template<class Archive>
    void serialize(Archive & archive, const unsigned int version)
    {
        archive & boost::serialization::base_object<AbstractCellBasedSimulationModifier<DIM,DIM> >(*this);
        archive & mInsertionRadius;
        archive & mInsertionRate;
        for (unsigned i=0; i<DIM; i++)
        {
            archive & mCentre[i];
        }
        archive & mMinimumSeparation;
        archive & mNumAngularBins;
        archive & mUseAxialRange;
        archive & mMinZ;
        archive & mMaxZ;
        archive & mNumAxialBins;
        archive & mCumulativeWeights;
        archive & mNumCellsInserted;
        archive & mNumInsertionsSkipped;
    }

    /** Tabulate the cumulative distribution of the weight function over theta (and z). */
    void BuildCumulativeWeights();

    /**
     * @param theta polar angle
     * @param z axial coordinate (used only in 3D)
     * @return the point on the insertion circle/cylinder at this position
     */
    c_vector<double, DIM> GetLocationOnSurface(double theta, double z) const;

    /**
     * Insert a single cell at the given location.
     *
     * @param rCellPopulation reference to the cell population
     * @param rLocation location of the new cell
     * @return whether the cell was inserted (false if too close to an existing cell)
     */
    bool InsertCell(AbstractCellPopulation<DIM,DIM>& rCellPopulation, const c_vector<double, DIM>& rLocation);

    /**
     * Draw a number from a Poisson distribution.
     *
     * @param mean the mean
     * @return the sample
     */
    static unsigned DrawPoisson(double mean);

    /**
     * Insert cells as described for SetPdeWeighting().
     *
     * @param rCellPopulation reference to the cell population
     */
    void InsertCellsUsingPde(AbstractCellPopulation<DIM,DIM>& rCellPopulation);

    /**
     * Try to insert a cell at each of a number of locations, updating the counts.
     *
     * @param rCellPopulation reference to the cell population
     * @param rLocations the locations
     */
    void InsertCellsAt(AbstractCellPopulation<DIM,DIM>& rCellPopulation, const std::vector<c_vector<double, DIM> >& rLocations);

public:

    /**
     * Constructor.
     *
     * @param pWeightFunction weight function of position (must be non-negative on the circle)
     * @param insertionRadius radius of the circle on which cells are inserted
     * @param insertionRate expected number of cells inserted per unit time
     */
    AngularWeightedCellInsertionModifier(boost::shared_ptr<AbstractBoundaryCondition<DIM> > pWeightFunction=boost::shared_ptr<AbstractBoundaryCondition<DIM> >(),
                                         double insertionRadius=1.0,
                                         double insertionRate=1.0);

    /** Destructor. */
    virtual ~AngularWeightedCellInsertionModifier();

    /** @param rCentre the centre of the insertion circle */
    void SetCentre(const c_vector<double, DIM>& rCentre);

    /** @param minimumSeparation the minimum distance from existing cells for an insertion to go ahead */
    void SetMinimumSeparation(double minimumSeparation);

    /** @param numAngularBins number of bins used to tabulate the weight function */
    void SetNumAngularBins(unsigned numAngularBins);

    /**
     * In 3D, insert cells over the cylinder surface with minZ <= z <= maxZ,
     * rather than on a circle.
     *
     * @param minZ minimum axial coordinate
     * @param maxZ maximum axial coordinate
     * @param numAxialBins number of axial bins used to tabulate the weight function (default 200)
     */
    void SetAxialRange(double minZ, double maxZ, unsigned numAxialBins=200);

    /**
     * Set a template cell, copied to create every inserted cell. The template
     * does not need to belong to the population, so the simulation may start
     * with no cells. If no template is set, the nearest existing cell is copied.
     *
     * @param pTemplateCell the template cell
     */
    void SetTemplateCell(CellPtr pTemplateCell);

    /**
     * Drive insertion by the solution of a PDE on the inner boundary of its FE mesh,
     * instead of by the weight function and fixed insertion rate (see the class
     * documentation). The weight function and insertion rate passed to the
     * constructor are then not used.
     *
     * @param pPdeModifier the PDE modifier
     * @param insertionRatePerUnitIntegral expected number of insertions per unit time
     *     per unit integral of the solution over the inner boundary
     */
    void SetPdeWeighting(boost::shared_ptr<ParabolicFixedDomainPdeModifier<DIM> > pPdeModifier,
                         double insertionRatePerUnitIntegral);

    /** @return the integral of the PDE solution over the inner boundary at the last time step (if SetPdeWeighting() has been called) */
    double GetLastBoundaryIntegral() const;

    /** @return the number of cells inserted so far */
    unsigned GetNumCellsInserted() const;

    /** @return the number of insertions skipped due to the minimum separation criterion */
    unsigned GetNumInsertionsSkipped() const;

    /**
     * Draw an insertion location from the distribution proportional to the weight
     * function over the insertion circle (or cylinder surface).
     * SetupSolve() must have been called first.
     *
     * @return the sampled location
     */
    c_vector<double, DIM> SampleLocation() const;

    /**
     * Overridden SetupSolve() method. Tabulates the weight function.
     *
     * @param rCellPopulation reference to the cell population
     * @param outputDirectory the output directory, relative to where Chaste output is stored
     */
    void SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory) override;

    /**
     * Overridden UpdateAtEndOfTimeStep() method. Inserts new cells.
     *
     * @param rCellPopulation reference to the cell population
     */
    void UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation) override;

    /**
     * Overridden OutputSimulationModifierParameters() method.
     *
     * @param rParamsFile the file stream to which the parameters are output
     */
    void OutputSimulationModifierParameters(out_stream& rParamsFile) override;
};

#include "SerializationExportWrapper.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(AngularWeightedCellInsertionModifier)

#endif /*ANGULARWEIGHTEDCELLINSERTIONMODIFIER_HPP_*/
