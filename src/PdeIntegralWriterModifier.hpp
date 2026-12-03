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

#ifndef PDEINTEGRALWRITERMODIFIER_HPP_
#define PDEINTEGRALWRITERMODIFIER_HPP_

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>

#include <vector>

#include "AbstractCellBasedSimulationModifier.hpp"
#include "AbstractPdeModifier.hpp"
#include "OutputFileHandler.hpp"

/**
 * A modifier that writes, at every output time step, the current time, the
 * number of cells, and the integral over the FE mesh of the solution of each
 * of a set of PDE modifiers, to the tab-separated file "pde_integrals.dat" in
 * the simulation output directory. The first line is a header naming the columns:
 *
 *     time  num_cells  integral_<name1>  integral_<name2> ...  total_<item1> ...
 *
 * where each name is the dependent variable name of the PDE modifier, and each
 * item is a CellData item (added with AddCellDataTotal()) whose sum over all
 * cells is written, e.g. the amount of a substance stored in cells. Integrals
 * are computed exactly for the piecewise-linear FE solution (element volume times
 * the mean of the nodal values).
 *
 * Add this modifier *after* the PDE modifiers so their solutions are set up
 * (and updated) before it writes. Not archived; only for use in serial.
 */
template<unsigned DIM>
class PdeIntegralWriterModifier : public AbstractCellBasedSimulationModifier<DIM,DIM>
{
private:

    /** The PDE modifiers whose solutions are integrated. */
    std::vector<boost::shared_ptr<AbstractPdeModifier<DIM> > > mPdeModifiers;

    /** The CellData items whose totals over all cells are written. */
    std::vector<std::string> mCellDataTotalNames;

    /** Output file. */
    out_stream mpOutputFile;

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
    }

    /**
     * Write a line of output for the current time.
     *
     * @param rCellPopulation reference to the cell population
     */
    void WriteData(AbstractCellPopulation<DIM,DIM>& rCellPopulation);

public:

    /** Default constructor. */
    PdeIntegralWriterModifier();

    /** Destructor. */
    virtual ~PdeIntegralWriterModifier();

    /**
     * Add a PDE modifier whose solution is to be integrated.
     *
     * @param pPdeModifier the PDE modifier
     */
    void AddPdeModifier(boost::shared_ptr<AbstractPdeModifier<DIM> > pPdeModifier);

    /**
     * Add a CellData item whose sum over all cells is to be written, in a column
     * named total_<name>. Cells without the item contribute zero.
     *
     * @param rName the name of the CellData item
     */
    void AddCellDataTotal(const std::string& rName);

    /**
     * Compute the integral of a piecewise-linear FE solution over its mesh.
     *
     * @param rPdeModifier the PDE modifier
     * @return the integral of its current solution
     */
    static double IntegrateSolution(AbstractPdeModifier<DIM>& rPdeModifier);

    /**
     * Overridden SetupSolve() method. Opens the file and writes the header and initial data.
     *
     * @param rCellPopulation reference to the cell population
     * @param outputDirectory the output directory, relative to where Chaste output is stored
     */
    void SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory) override;

    /**
     * Overridden UpdateAtEndOfTimeStep() method. Does nothing.
     *
     * @param rCellPopulation reference to the cell population
     */
    void UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation) override;

    /**
     * Overridden UpdateAtEndOfOutputTimeStep() method. Writes a line of data.
     *
     * @param rCellPopulation reference to the cell population
     */
    void UpdateAtEndOfOutputTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation) override;

    /**
     * Overridden UpdateAtEndOfSolve() method. Closes the file.
     *
     * @param rCellPopulation reference to the cell population
     */
    void UpdateAtEndOfSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation) override;

    /**
     * Overridden OutputSimulationModifierParameters() method.
     *
     * @param rParamsFile the file stream to which the parameters are output
     */
    void OutputSimulationModifierParameters(out_stream& rParamsFile) override;
};

#include "SerializationExportWrapper.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(PdeIntegralWriterModifier)

#endif /*PDEINTEGRALWRITERMODIFIER_HPP_*/
