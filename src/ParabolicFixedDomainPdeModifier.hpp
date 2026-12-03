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

#ifndef PARABOLICFIXEDDOMAINPDEMODIFIER_HPP_
#define PARABOLICFIXEDDOMAINPDEMODIFIER_HPP_

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>

#include "ParabolicBoxDomainPdeModifier.hpp"
#include "TetrahedralMesh.hpp"

#include <set>
#include <vector>

/**
 * A modifier class in which a linear parabolic PDE coupled to a cell-based simulation
 * is solved on a fixed, arbitrary (user-supplied) finite element mesh.
 *
 * This is a version of ParabolicBoxDomainPdeModifier that, instead of generating a
 * regular FE mesh on a cuboid (box) domain, takes an arbitrary TetrahedralMesh in its
 * constructor. By default the boundary condition supplied to the constructor is imposed
 * as a Dirichlet condition on *all* boundary nodes of the supplied mesh. For example,
 * for an annular mesh the condition is applied on both the internal and external
 * boundaries.
 *
 * Alternatively, separate boundary conditions may be set on the "inner" and "outer"
 * boundaries using SetInnerBoundaryCondition() and SetOuterBoundaryCondition(), each
 * of which may independently be Dirichlet or Neumann. Boundary nodes/elements are
 * classified as inner or outer according to their radial distance from the domain
 * centre (settable via SetDomainCentre(), defaults to the origin), split at the
 * mid-radius of the boundary. If both setters are left uncalled, the constructor
 * behaviour (Dirichlet everywhere) is retained.
 *
 * In 3D the domain is taken to be a cylindrical annulus with its axis parallel to
 * the z axis through the domain centre: radial distance is measured in the x-y
 * plane, and the flat end caps (boundary faces lying in the planes of minimum and
 * maximum z of the boundary) form a third, "end", boundary. By default the end
 * caps have a zero-flux condition; this may be changed with SetEndBoundaryCondition().
 * Nodes on the rims, shared by an end cap and the inner/outer surface, are treated
 * as inner/outer nodes.
 *
 * Notes:
 *  - The supplied mesh is NOT deleted by this class; it must outlive the modifier.
 *  - All cells in the population must remain inside the supplied mesh, so an
 *    appropriate cell population boundary condition should be used.
 *  - Moving the solution with the cells (SetMoveSolutionWithCells) is not supported,
 *    as it relies on regenerating a box mesh.
 *  - The population may be empty at the start of the simulation (for example if
 *    cells are added later by another modifier); in that case the initial
 *    condition is the uniform value set by SetEmptyPopulationInitialCondition().
 *  - Archiving does not restore the FE mesh or the boundary condition objects; these
 *    must be re-supplied on load.
 */
template<unsigned DIM>
class ParabolicFixedDomainPdeModifier : public ParabolicBoxDomainPdeModifier<DIM>
{
private:

    /** Whether separate inner/outer boundary conditions have been set. */
    bool mUseSeparateBoundaryConditions;

    /** Boundary condition imposed on the inner boundary (used if mUseSeparateBoundaryConditions). */
    boost::shared_ptr<AbstractBoundaryCondition<DIM> > mpInnerBoundaryCondition;

    /** Whether the inner boundary condition is Neumann (false corresponds to Dirichlet). */
    bool mIsInnerNeumannBoundaryCondition;

    /** Boundary condition imposed on the outer boundary (used if mUseSeparateBoundaryConditions). */
    boost::shared_ptr<AbstractBoundaryCondition<DIM> > mpOuterBoundaryCondition;

    /** Whether the outer boundary condition is Neumann (false corresponds to Dirichlet). */
    bool mIsOuterNeumannBoundaryCondition;

    /** Boundary condition imposed on the end caps in 3D (null, the default, means zero flux). */
    boost::shared_ptr<AbstractBoundaryCondition<DIM> > mpEndBoundaryCondition;

    /** Whether the end boundary condition is Neumann (false corresponds to Dirichlet). */
    bool mIsEndNeumannBoundaryCondition;

    /** Centre from which boundary nodes/elements are classified as inner or outer. Defaults to the origin. */
    c_vector<double, DIM> mDomainCentre;

    /** Uniform initial condition used if the population is empty at the start (default 0.0). */
    double mEmptyPopulationInitialCondition;

    /** Needed for serialization. */
    friend class boost::serialization::access;
    /**
     * Boost Serialization method for archiving/checkpointing.
     * Archives the object and its member variables.
     *
     * Note that the boundary condition objects are not archived; they must be
     * re-supplied after loading.
     *
     * @param archive  The boost archive.
     * @param version  The current version of this class.
     */
    template<class Archive>
    void serialize(Archive & archive, const unsigned int version)
    {
        archive & boost::serialization::base_object<ParabolicBoxDomainPdeModifier<DIM> >(*this);
        archive & mUseSeparateBoundaryConditions;
        archive & mIsInnerNeumannBoundaryCondition;
        archive & mIsOuterNeumannBoundaryCondition;
        for (unsigned i=0; i<DIM; i++)
        {
            archive & mDomainCentre[i];
        }
        archive & mEmptyPopulationInitialCondition;
    }

    /**
     * @param rLocation a location
     * @return the radial distance of the location from the domain centre: the full
     *     distance in 1D/2D, and the distance in the x-y plane (from the axis) in 3D
     */
    double GetRadialDistance(const c_vector<double, DIM>& rLocation) const;

    /**
     * Work out the geometry used to classify the boundary of the FE mesh into
     * inner, outer and (in 3D) end-cap parts.
     *
     * @param rMinZ filled in with the minimum z of the boundary nodes (3D only)
     * @param rMaxZ filled in with the maximum z of the boundary nodes (3D only)
     * @param rThresholdRadius filled in with the radius separating inner from outer
     *     (the mid-radius of the lateral boundary nodes)
     * @param rLateralNodes filled in with the indices of nodes on the inner/outer
     *     (lateral) surfaces, i.e. on any boundary element that is not an end cap
     */
    void ClassifyBoundary(double& rMinZ, double& rMaxZ, double& rThresholdRadius,
                          std::set<unsigned>& rLateralNodes) const;

    /**
     * @param pElement a boundary element
     * @param minZ the minimum z of the boundary nodes (from ClassifyBoundary())
     * @param maxZ the maximum z of the boundary nodes (from ClassifyBoundary())
     * @return whether the element lies on an end cap (in 3D: all its nodes are at
     *     the minimum, or all at the maximum, z); always false in 1D/2D
     */
    bool IsEndBoundaryElement(const BoundaryElement<DIM-1,DIM>* pElement, double minZ, double maxZ) const;

    /**
     * @param pElement a boundary element that is not an end cap
     * @param thresholdRadius the radius separating inner from outer (from ClassifyBoundary())
     * @return whether the element is on the inner boundary (by the mean radial
     *     distance of its nodes)
     */
    bool IsInnerLateralBoundaryElement(const BoundaryElement<DIM-1,DIM>* pElement, double thresholdRadius) const;

public:

    /**
     * Constructor.
     *
     * @param pPde A shared pointer to a linear PDE object (defaults to NULL)
     * @param pBoundaryCondition A shared pointer to an abstract boundary condition
     *     (defaults to NULL, corresponding to a constant boundary condition with value zero)
     * @param pFeMesh A pointer to an arbitrary tetrahedral mesh on which to solve the PDE
     *     (defaults to NULL). The Dirichlet boundary condition is applied on all boundary
     *     nodes of this mesh. The mesh is not owned (and not deleted) by this class.
     * @param solution solution vector (defaults to NULL)
     */
    ParabolicFixedDomainPdeModifier(boost::shared_ptr<AbstractLinearPde<DIM,DIM> > pPde=boost::shared_ptr<AbstractLinearPde<DIM,DIM> >(),
                                    boost::shared_ptr<AbstractBoundaryCondition<DIM> > pBoundaryCondition=boost::shared_ptr<AbstractBoundaryCondition<DIM> >(),
                                    TetrahedralMesh<DIM,DIM>* pFeMesh=nullptr,
                                    Vec solution=nullptr);

    /**
     * Destructor.
     */
    ~ParabolicFixedDomainPdeModifier() override = default;

    /**
     * Set the boundary condition to impose on the inner boundary (the part of the
     * boundary nearer the domain centre).
     *
     * Calling this (or SetOuterBoundaryCondition) switches the modifier to
     * separate inner/outer boundary condition mode; the unset boundary defaults
     * to the constructor-supplied Dirichlet condition.
     *
     * @param pBoundaryCondition the boundary condition object
     * @param isNeumannBoundaryCondition whether the condition is Neumann (false for Dirichlet)
     */
    void SetInnerBoundaryCondition(boost::shared_ptr<AbstractBoundaryCondition<DIM> > pBoundaryCondition,
                                   bool isNeumannBoundaryCondition);

    /**
     * Set the boundary condition to impose on the outer boundary (the part of the
     * boundary further from the domain centre).
     *
     * Calling this (or SetInnerBoundaryCondition) switches the modifier to
     * separate inner/outer boundary condition mode; the unset boundary defaults
     * to the constructor-supplied Dirichlet condition.
     *
     * @param pBoundaryCondition the boundary condition object
     * @param isNeumannBoundaryCondition whether the condition is Neumann (false for Dirichlet)
     */
    void SetOuterBoundaryCondition(boost::shared_ptr<AbstractBoundaryCondition<DIM> > pBoundaryCondition,
                                   bool isNeumannBoundaryCondition);

    /**
     * Set the boundary condition to impose on the end caps of a 3D cylindrical
     * annulus (ignored in 1D/2D). If not called, the end caps have zero flux.
     * Only used in separate inner/outer boundary condition mode.
     *
     * @param pBoundaryCondition the boundary condition object
     * @param isNeumannBoundaryCondition whether the condition is Neumann (false for Dirichlet)
     */
    void SetEndBoundaryCondition(boost::shared_ptr<AbstractBoundaryCondition<DIM> > pBoundaryCondition,
                                 bool isNeumannBoundaryCondition);

    /**
     * Set the centre used to classify boundary nodes/elements as inner or outer.
     *
     * @param rDomainCentre the domain centre
     */
    void SetDomainCentre(const c_vector<double, DIM>& rDomainCentre);

    /**
     * @return mDomainCentre
     */
    const c_vector<double, DIM>& rGetDomainCentre() const;

    /**
     * @return the boundary elements of the FE mesh on the inner boundary (in 3D,
     *     the inner lateral surface, excluding the end caps), classified as for
     *     the inner boundary condition
     */
    std::vector<BoundaryElement<DIM-1,DIM>*> GetInnerBoundaryElements() const;

    /**
     * Set the uniform initial condition used when the population is empty at the
     * start of the simulation (otherwise the initial condition is taken from the
     * cells' CellData, as in ParabolicBoxDomainPdeModifier).
     *
     * @param initialCondition the initial value of the solution
     */
    void SetEmptyPopulationInitialCondition(double initialCondition);

    /**
     * Overridden SetupSolve() method.
     *
     * As ParabolicBoxDomainPdeModifier::SetupSolve(), except that an empty
     * population is allowed, in which case the solution is initialised to
     * mEmptyPopulationInitialCondition.
     *
     * @param rCellPopulation reference to the cell population
     * @param outputDirectory the output directory, relative to where Chaste output is stored
     */
    void SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory) override;

    /**
     * Overridden ConstructBoundaryConditionsContainer() method.
     *
     * If separate inner/outer boundary conditions have been set, impose each
     * (Dirichlet or Neumann) on its part of the boundary; otherwise fall back
     * to the default behaviour (Dirichlet on all boundary nodes).
     *
     * @param rCellPopulation reference to the cell population
     *
     * @return the full boundary conditions container
     */
    std::shared_ptr<BoundaryConditionsContainer<DIM,DIM,1> > ConstructBoundaryConditionsContainer(AbstractCellPopulation<DIM,DIM>& rCellPopulation) override;

    /**
     * Overridden OutputSimulationModifierParameters() method.
     * Output any simulation modifier parameters to file.
     *
     * @param rParamsFile the file stream to which the parameters are output
     */
    void OutputSimulationModifierParameters(out_stream& rParamsFile) override;
};

#include "SerializationExportWrapper.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(ParabolicFixedDomainPdeModifier)

namespace boost
{
namespace serialization
{
template<class Archive, unsigned DIM>
inline void save_construct_data(
    Archive & ar, const ParabolicFixedDomainPdeModifier<DIM> * t, const unsigned int file_version)
{
    if (t->GetSolution())
    {
        std::string archive_filename = ArchiveLocationInfo::GetArchiveDirectory() + "solution.vec";
        PetscTools::DumpPetscObject(t->GetSolution(), archive_filename);
    }
}

template<class Archive, unsigned DIM>
inline void load_construct_data(
    Archive & ar, ParabolicFixedDomainPdeModifier<DIM> * t, const unsigned int file_version)
{
    Vec solution = nullptr;

    std::string archive_filename = ArchiveLocationInfo::GetArchiveDirectory() + "solution.vec";
    FileFinder file_finder(archive_filename, RelativeTo::Absolute);

    if (file_finder.Exists())
    {
        PetscTools::ReadPetscObject(solution, archive_filename);
    }

    // Note: the FE mesh is not archived, so must be re-supplied after loading
    ::new(t)ParabolicFixedDomainPdeModifier<DIM>(boost::shared_ptr<AbstractLinearPde<DIM, DIM> >(),
                                                 boost::shared_ptr<AbstractBoundaryCondition<DIM> >(),
                                                 nullptr,
                                                 solution);
}
}
} // namespace ...

#endif /*PARABOLICFIXEDDOMAINPDEMODIFIER_HPP_*/
