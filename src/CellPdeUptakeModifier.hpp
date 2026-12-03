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

#ifndef CELLPDEUPTAKEMODIFIER_HPP_
#define CELLPDEUPTAKEMODIFIER_HPP_

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>

#include <map>
#include <string>

#include "AbstractCellBasedSimulationModifier.hpp"
#include "AbstractBoxDomainPdeModifier.hpp"
#include "AveragedSourceParabolicPde.hpp"

/**
 * A modifier that keeps a running total, for each cell, of the amount of a
 * substance it has taken up from an AveragedSourceParabolicPde, and stores it in
 * the cell's CellData under a given name (e.g. "lipid_stored").
 *
 * The amount is computed in the same way as the PDE solver removes it, so that
 * summed over cells it equals the amount lost from the PDE through the source
 * term. AveragedSourceParabolicPde uses the source term (a*u + b)*rho_E on each
 * FE element E, where rho_E = n_E/|E| is the number of (non-apoptotic) cells in E
 * divided by its volume, and SimpleLinearParabolicSolver evaluates it with the
 * solution u^n from the start of the time step. Integrating over E, the amount
 * removed from the PDE in a time step dt is -(a*mean_E(u^n) + b)*n_E*dt, where
 * mean_E(u^n) is the mean of the nodal values on E (exact for linear elements).
 * Each cell in E is therefore credited with
 *
 *     uptake = -(a*mean_E(u^n) + b)*w*dt,
 *
 * where w = 1 (or the cell volume if the PDE scales by cell volume). For an
 * uptake-only PDE (b = 0, a < 0) this is non-negative; a positive b (secretion)
 * gives a negative contribution.
 *
 * This modifier must be added to the simulation *before* the PDE modifier it
 * tracks (and after any modifier that adds cells), so that it sees the
 * solution u^n and the same cell positions that the PDE modifier then uses
 * to set up its source terms. Not archived; only for use in serial.
 */
template<unsigned DIM>
class CellPdeUptakeModifier : public AbstractCellBasedSimulationModifier<DIM,DIM>
{
private:

    /** The PDE modifier whose uptake is tracked. */
    boost::shared_ptr<AbstractBoxDomainPdeModifier<DIM> > mpPdeModifier;

    /** The name of the CellData item in which the cumulative uptake is stored. */
    std::string mStoredVariableName;

    /** Cache of the FE element containing each cell, used as an initial guess. */
    std::map<CellPtr, unsigned> mCellElementMap;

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
        archive & mStoredVariableName;
    }

    /**
     * Make sure every cell has the stored item (cells added since the last call,
     * or at the start, get zero).
     *
     * @param rCellPopulation reference to the cell population
     */
    void InitialiseMissingItems(AbstractCellPopulation<DIM,DIM>& rCellPopulation);

public:

    /**
     * Constructor.
     *
     * @param pPdeModifier the PDE modifier to track; its PDE must be an AveragedSourceParabolicPde
     * @param storedVariableName the name of the CellData item for the cumulative uptake
     */
    CellPdeUptakeModifier(boost::shared_ptr<AbstractBoxDomainPdeModifier<DIM> > pPdeModifier = boost::shared_ptr<AbstractBoxDomainPdeModifier<DIM> >(),
                          std::string storedVariableName = "stored");

    /** Destructor. */
    virtual ~CellPdeUptakeModifier();

    /** @return the name of the CellData item for the cumulative uptake */
    const std::string& rGetStoredVariableName() const;

    /**
     * Overridden SetupSolve() method. Sets the stored item to zero on all cells.
     *
     * @param rCellPopulation reference to the cell population
     * @param outputDirectory the output directory, relative to where Chaste output is stored
     */
    void SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory) override;

    /**
     * Overridden UpdateAtEndOfTimeStep() method. Adds each cell's uptake over this
     * time step to its stored item.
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
EXPORT_TEMPLATE_CLASS_SAME_DIMS(CellPdeUptakeModifier)

#endif /*CELLPDEUPTAKEMODIFIER_HPP_*/
