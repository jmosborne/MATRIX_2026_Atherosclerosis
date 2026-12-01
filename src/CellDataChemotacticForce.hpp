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

#ifndef CELLDATACHEMOTACTICFORCE_HPP_
#define CELLDATACHEMOTACTICFORCE_HPP_

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>
#include <boost/serialization/string.hpp>

#include "AbstractForce.hpp"

/**
 * A chemotactic force that moves cells up the gradient of a PDE solution variable.
 *
 * The gradient is read from the CellData items "<variable>_grad_x" (etc.), which are
 * written by a PDE modifier (e.g. ParabolicFixedDomainPdeModifier) when its
 * SetOutputGradient(true) method has been called.
 *
 * The force on each cell is F = chi * grad(c), i.e. directed up the gradient.
 */
template<unsigned DIM>
class CellDataChemotacticForce : public AbstractForce<DIM>
{
private:

    /** Chemotaxis coefficient chi (default 1.0). */
    double mChemotaxisCoefficient;

    /** Name of the PDE solution variable whose gradient drives the force (default "concentration"). */
    std::string mVariableName;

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
        archive & boost::serialization::base_object<AbstractForce<DIM> >(*this);
        archive & mChemotaxisCoefficient;
        archive & mVariableName;
    }

public:

    /**
     * Constructor.
     */
    CellDataChemotacticForce();

    /**
     * Destructor.
     */
    ~CellDataChemotacticForce() override = default;

    /**
     * Set mChemotaxisCoefficient.
     *
     * @param chemotaxisCoefficient the chemotaxis coefficient chi
     */
    void SetChemotaxisCoefficient(double chemotaxisCoefficient);

    /**
     * @return mChemotaxisCoefficient
     */
    double GetChemotaxisCoefficient() const;

    /**
     * Set mVariableName.
     *
     * @param variableName the name of the PDE solution variable
     */
    void SetVariableName(std::string variableName);

    /**
     * @return mVariableName
     */
    std::string GetVariableName() const;

    /**
     * Overridden AddForceContribution() method.
     *
     * @param rCellPopulation reference to the cell population
     */
    void AddForceContribution(AbstractCellPopulation<DIM>& rCellPopulation) override;

    /**
     * Overridden OutputForceParameters() method.
     *
     * @param rParamsFile the file stream to which the parameters are output
     */
    void OutputForceParameters(out_stream& rParamsFile) override;
};

#include "SerializationExportWrapper.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(CellDataChemotacticForce)

#endif /*CELLDATACHEMOTACTICFORCE_HPP_*/
