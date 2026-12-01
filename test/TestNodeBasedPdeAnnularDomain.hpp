#ifndef TESTNODEBASEDPDEANNULARDOMAIN_ATHEROSCLEROSIS_HPP_
#define TESTNODEBASEDPDEANNULARDOMAIN_ATHEROSCLEROSIS_HPP_

#include <cxxtest/TestSuite.h>

#include "AbstractCellBasedTestSuite.hpp"
#include "FakePetscSetup.hpp"
#include "ChastePoint.hpp"
#include "ConstBoundaryCondition.hpp"
#include "NodeBasedCellPopulation.hpp"
#include "NodesOnlyMesh.hpp"
#include "OffLatticeSimulation.hpp"
#include "ParabolicFixedDomainPdeModifier.hpp"
#include "SimpleLogarithmicRepulsionForce.hpp"
#include "DiffusionForce.hpp"
#include "DifferentiatedCellProliferativeType.hpp"
#include "UniformCellCycleModel.hpp"
#include "AveragedSourceParabolicPde.hpp"
#include "WildTypeCellMutationState.hpp"
#include "SphereGeometryBoundaryCondition.hpp"
#include "TetrahedralMesh.hpp"
#include "TrianglesMeshReader.hpp"
#include "ReplicatableVector.hpp"

#include "SmartPointers.hpp"

class TestNodeBasedPdeAnnularDomain_Atherosclerosis : public AbstractCellBasedTestSuite
{
public:
    void TestNodeBasedPdeWithZeroDirichletOnAnnulusBoundaries()
    {
        EXIT_IF_PARALLEL;

        /*
         * Load an annular FE mesh (inner radius 0.35, outer radius 0.5) and scale
         * it by 20 to give an annulus with inner radius 7.0 and outer radius 10.0.
         */
        TrianglesMeshReader<2,2> mesh_reader("mesh/test/data/annuli/circular_annulus_960_elements");
        TetrahedralMesh<2,2> fe_mesh;
        fe_mesh.ConstructFromMeshReader(mesh_reader);
        fe_mesh.Scale(20.0, 20.0);

        // Create cells on rings lying within the annulus
        std::vector<Node<2>*> nodes;
        unsigned node_index = 0;
        std::vector<double> ring_radii = {7.8, 8.5, 9.2};
        for (double ring_radius : ring_radii)
        {
            unsigned num_cells_on_ring = static_cast<unsigned>(2.0*M_PI*ring_radius);
            for (unsigned i=0; i<num_cells_on_ring/5; i++)
            {
                double theta = 2.0*M_PI*i/num_cells_on_ring;
                nodes.push_back(new Node<2>(node_index, false, ring_radius*cos(theta), ring_radius*sin(theta)));
                node_index++;
            }
        }

        NodesOnlyMesh<2> mesh;
        mesh.ConstructNodesWithoutMesh(nodes, 1.5);

        std::vector<CellPtr> cells;
        MAKE_PTR(WildTypeCellMutationState, p_state);
        MAKE_PTR(DifferentiatedCellProliferativeType, p_proliferative_type);

        for (unsigned i=0; i<mesh.GetNumNodes(); i++)
        {
            UniformCellCycleModel* p_model = new UniformCellCycleModel();
            p_model->SetDimension(2);

            CellPtr p_cell(new Cell(p_state, p_model));
            p_cell->SetCellProliferativeType(p_proliferative_type);
            p_model->SetBirthTime(-1.0);
            p_cell->GetCellData()->SetItem("concentration", 0.0);
            cells.push_back(p_cell);
        }

        NodeBasedCellPopulation<2> population(mesh, cells);

        for (unsigned i=0; i<population.GetNumNodes(); i++)
        {
            population.GetNode(i)->SetRadius(0.5);
        }

        OffLatticeSimulation<2> simulator(population);
        simulator.SetOutputDirectory("TestNodeBasedPdeAnnularDomain_Atherosclerosis");
        simulator.SetDt(1.0/200.0);
        simulator.SetSamplingTimestepMultiple(200);
        simulator.SetEndTime(20.0);

        RandomNumberGenerator::Instance()->Reseed(271828);

        MAKE_PTR(SimpleLogarithmicRepulsionForce<2>, p_repulsion_force);
        simulator.AddForce(p_repulsion_force);

        MAKE_PTR(DiffusionForce<2>, p_diffusion_force);
        p_diffusion_force->SetAbsoluteTemperature(296.0);
        p_diffusion_force->SetViscosity(1.0);
        simulator.AddForce(p_diffusion_force);

        /*
         * Keep cells within the annular shell [7.5, 9.5], safely inside the
         * PDE domain [7.0, 10.0]. SphereGeometryBoundaryCondition confines cells
         * to within mMaximumDistance of the sphere (circle) surface.
         */
        c_vector<double,2> circle_centre = zero_vector<double>(2);
        double circle_radius = 8.5;
        double maximum_distance = 1.0;
        MAKE_PTR_ARGS(SphereGeometryBoundaryCondition<2>, p_annulus_boundary,
                      (&population, circle_centre, circle_radius, maximum_distance));
        simulator.AddCellPopulationBoundaryCondition(p_annulus_boundary);

        // Set up the PDE on the annular domain with zero Dirichlet conditions
        // on both the internal and external boundaries
        double constantSourceCoefficient = 1.0;
        double linearSourceCoefficient = 0.0;
        double diffusionCoefficient = 1.0;
        double duDtCoefficient = 1.0;
        bool scaleByCellVolume = false;

        MAKE_PTR_ARGS(AveragedSourceParabolicPde<2>, p_pde,
                      (population, constantSourceCoefficient, linearSourceCoefficient,
                       diffusionCoefficient, duDtCoefficient, scaleByCellVolume));
        MAKE_PTR_ARGS(ConstBoundaryCondition<2>, p_zero_bc, (0.0));

        MAKE_PTR_ARGS(ParabolicFixedDomainPdeModifier<2>, p_pde_modifier,
                      (p_pde, p_zero_bc, &fe_mesh));
        p_pde_modifier->SetDependentVariableName("concentration");
        simulator.AddSimulationModifier(p_pde_modifier);

        simulator.Solve();

        // Cells remain within the annulus
        for (unsigned i=0; i<population.GetNumNodes(); i++)
        {
            c_vector<double,2> location = population.GetNode(i)->rGetLocation();
            double radius = norm_2(location);
            TS_ASSERT_LESS_THAN_EQUALS(radius, 9.52);
            TS_ASSERT_LESS_THAN_EQUALS(7.48, radius);
        }

        // The Dirichlet condition holds on both the internal and external
        // boundaries of the annulus
        ReplicatableVector solution_repl(p_pde_modifier->GetSolution());
        for (TetrahedralMesh<2,2>::BoundaryNodeIterator node_iter = fe_mesh.GetBoundaryNodeIteratorBegin();
             node_iter != fe_mesh.GetBoundaryNodeIteratorEnd();
             ++node_iter)
        {
            TS_ASSERT_DELTA(solution_repl[(*node_iter)->GetIndex()], 0.0, 1e-9);
        }

        // The solution is non-trivial in the interior and has been passed to the cells
        bool some_cell_has_positive_concentration = false;
        for (AbstractCellPopulation<2>::Iterator cell_iter = population.Begin();
             cell_iter != population.End();
             ++cell_iter)
        {
            double concentration = cell_iter->GetCellData()->GetItem("concentration");
            TS_ASSERT_LESS_THAN_EQUALS(0.0, concentration);
            if (concentration > 0.0)
            {
                some_cell_has_positive_concentration = true;
            }
        }
        TS_ASSERT(some_cell_has_positive_concentration);
    }
};

#endif // TESTNODEBASEDPDEANNULARDOMAIN_ATHEROSCLEROSIS_HPP_
