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

#ifndef HARDCYLINDERBOUNDARYCONDITION_HPP_
#define HARDCYLINDERBOUNDARYCONDITION_HPP_

#include "AbstractCellPopulationBoundaryCondition.hpp"

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>

/**
 * A hard cylindrical cell population boundary condition, which keeps cells either
 * within an infinitely long cylinder (isInside = true) or outside it
 * (isInside = false). The cylinder axis is parallel to the z axis and passes
 * through the given centre. Any cell crossing the cylinder surface is projected
 * radially (in the x-y plane, keeping its z coordinate) back onto it.
 *
 * In 2D the cylinder is a circle, and this is identical to HardSphereBoundaryCondition.
 * To confine cells along the axis as well, combine with PlaneBoundaryConditions.
 */
template<unsigned DIM>
class HardCylinderBoundaryCondition : public AbstractCellPopulationBoundaryCondition<DIM>
{
private:

    /** A point on the cylinder axis. */
    c_vector<double, DIM> mCentre;

    /** The radius of the cylinder. */
    double mRadius;

    /** Whether cells are kept inside the cylinder (true) or outside it (false). */
    bool mIsInside;

    /** Needed for serialization. */
    friend class boost::serialization::access;
    /**
     * Serialize the object.
     *
     * @param archive the archive
     * @param version the current version of this class
     */
    template<class Archive>
    void serialize(Archive & archive, const unsigned int version)
    {
        archive & boost::serialization::base_object<AbstractCellPopulationBoundaryCondition<DIM> >(*this);
    }

public:

    /**
     * Constructor.
     *
     * @param pCellPopulation pointer to the cell population
     * @param centre a point on the cylinder axis (which is parallel to the z axis)
     * @param radius the radius of the cylinder
     * @param isInside whether cells are kept inside the cylinder (true, default) or outside it (false)
     */
    HardCylinderBoundaryCondition(AbstractCellPopulation<DIM>* pCellPopulation,
                                c_vector<double, DIM> centre,
                                double radius,
                                bool isInside=true);

    /**
     * @return #mCentre.
     */
    const c_vector<double, DIM>& rGetCentre() const;

    /**
     * @return #mRadius.
     */
    double GetRadius() const;

    /**
     * @return #mIsInside.
     */
    bool GetIsInside() const;

    /**
     * Overridden ImposeBoundaryCondition() method.
     *
     * Any cell on the wrong side of the cylinder surface is projected radially onto it.
     *
     * @param rOldLocations the node locations before any boundary conditions are applied
     */
    void ImposeBoundaryCondition(const std::map<Node<DIM>*, c_vector<double, DIM> >& rOldLocations);

    /**
     * Overridden VerifyBoundaryCondition() method.
     * Verify the boundary conditions have been applied.
     * This is called after ImposeBoundaryCondition() to ensure the condition is still satisfied.
     *
     * @return whether the boundary conditions are satisfied.
     */
    bool VerifyBoundaryCondition();

    /**
     * Overridden OutputCellPopulationBoundaryConditionParameters() method.
     * Output cell population boundary condition parameters to file.
     *
     * @param rParamsFile the file stream to which the parameters are output
     */
    void OutputCellPopulationBoundaryConditionParameters(out_stream& rParamsFile);
};

#include "SerializationExportWrapper.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(HardCylinderBoundaryCondition)

namespace boost
{
namespace serialization
{
/**
 * Serialize information required to construct a HardCylinderBoundaryCondition.
 */
template<class Archive, unsigned DIM>
inline void save_construct_data(
    Archive & ar, const HardCylinderBoundaryCondition<DIM>* t, const unsigned int file_version)
{
    // Save data required to construct instance
    const AbstractCellPopulation<DIM>* const p_cell_population = t->GetCellPopulation();
    ar << p_cell_population;

    // Archive c_vectors one component at a time
    c_vector<double, DIM> centre = t->rGetCentre();
    for (unsigned i=0; i<DIM; i++)
    {
        ar << centre[i];
    }

    // Archive other member variables
    double radius = t->GetRadius();
    ar << radius;
    bool is_inside = t->GetIsInside();
    ar << is_inside;
}

/**
 * De-serialize constructor parameters and initialize a HardCylinderBoundaryCondition.
 */
template<class Archive, unsigned DIM>
inline void load_construct_data(
    Archive & ar, HardCylinderBoundaryCondition<DIM>* t, const unsigned int file_version)
{
    // Retrieve data from archive required to construct new instance
    AbstractCellPopulation<DIM>* p_cell_population;
    ar >> p_cell_population;

    // Retrieve c_vectors one component at a time
    c_vector<double, DIM> centre;
    for (unsigned i=0; i<DIM; i++)
    {
        ar >> centre[i];
    }

    // Retrieve other member variables
    double radius;
    ar >> radius;
    bool is_inside;
    ar >> is_inside;

    // Invoke inplace constructor to initialise instance
    ::new(t)HardCylinderBoundaryCondition<DIM>(p_cell_population, centre, radius, is_inside);
}
}
} // namespace ...

#endif /*HARDCYLINDERBOUNDARYCONDITION_HPP_*/
