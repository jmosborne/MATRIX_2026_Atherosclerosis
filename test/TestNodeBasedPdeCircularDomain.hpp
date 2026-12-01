#ifndef TESTNODEBASEDPDECIRCULARDOMAIN_ATHEROSCLEROSIS_HPP_
#define TESTNODEBASEDPDECIRCULARDOMAIN_ATHEROSCLEROSIS_HPP_

#include <cxxtest/TestSuite.h>

#include "AbstractCellBasedTestSuite.hpp"
#include "FakePetscSetup.hpp"
#include "ChasteCuboid.hpp"
#include "ChastePoint.hpp"
#include "ConstBoundaryCondition.hpp"
#include "HoneycombMeshGenerator.hpp"
#include "NodeBasedCellPopulation.hpp"
#include "NodesOnlyMesh.hpp"
#include "OffLatticeSimulation.hpp"
#include "ParabolicBoxDomainPdeModifier.hpp"
#include "PlaneBoundaryCondition.hpp"
#include "SimpleLogarithmicRepulsionForce.hpp"
#include "DiffusionForce.hpp"
#include "DifferentiatedCellProliferativeType.hpp"
#include "UniformCellCycleModel.hpp"
#include "AveragedSourceParabolicPde.hpp"
#include "WildTypeCellMutationState.hpp"
#include "SphereGeometryBoundaryCondition.hpp"

#include "SmartPointers.hpp"

class TestNodeBasedPdeCircularDomain_Atherosclerosis : public AbstractCellBasedTestSuite
{
public:
    void TestNodeBasedPdeWithZeroDirichletBoxAndCircleConstraint()
    {
        EXIT_IF_PARALLEL;

        HoneycombMeshGenerator generator(4, 4, 0);
        boost::shared_ptr<MutableMesh<2,2> > p_generating_mesh = generator.GetMesh();

        NodesOnlyMesh<2>* p_mesh = new NodesOnlyMesh<2>; 
        p_mesh->ConstructNodesWithoutMesh(*p_generating_mesh, 1.5);

        std::vector<CellPtr> cells;
        MAKE_PTR(WildTypeCellMutationState, p_state);
        MAKE_PTR(DifferentiatedCellProliferativeType, p_proliferative_type);

        for (unsigned i=0; i<p_mesh->GetNumNodes(); i++)
        {
            UniformCellCycleModel* p_model = new UniformCellCycleModel();
            p_model->SetDimension(2);

            CellPtr p_cell(new Cell(p_state, p_model));
            p_cell->SetCellProliferativeType(p_proliferative_type);
            p_model->SetBirthTime(-1.0);
            p_cell->GetCellData()->SetItem("concentration", 0.0);
            cells.push_back(p_cell);
        }

        NodeBasedCellPopulation<2> population(*p_mesh, cells);

        for (unsigned node_index=0; node_index<population.GetNumNodes(); node_index++)
        {
            population.GetNode(node_index)->SetRadius(0.5);
        }

        OffLatticeSimulation<2> simulator(population);
        simulator.SetOutputDirectory("TestNodeBasedPdeCircularDomain_Atherosclerosis");
        simulator.SetDt(1.0/200.0);
        simulator.SetSamplingTimestepMultiple(200);
        simulator.SetEndTime(10.0);

        RandomNumberGenerator::Instance()->Reseed(271828);

        MAKE_PTR(SimpleLogarithmicRepulsionForce<2>, p_repulsion_force);
        simulator.AddForce(p_repulsion_force);

        MAKE_PTR(DiffusionForce<2>, p_diffusion_force);
        p_diffusion_force->SetAbsoluteTemperature(296.0);
        p_diffusion_force->SetViscosity(1.0);
        simulator.AddForce(p_diffusion_force);

        MAKE_PTR_ARGS(ConstBoundaryCondition<2>, p_zero_bc, (0.0));
        ChastePoint<2> lower_left(-5.0, -5.0);
        ChastePoint<2> upper_right(5.0, 5.0);
        MAKE_PTR_ARGS(ChasteCuboid<2>, p_cuboid, (lower_left, upper_right));

        double constantSourceCoefficient = 1.0;
        double linearSourceCoefficient = 0.0;
        double diffusionCoefficient = 1.0;
        double duDtCoefficient = 1.0;
        bool scaleByCellVolume = false;

        MAKE_PTR_ARGS(AveragedSourceParabolicPde<2>, p_pde,
                      (population, constantSourceCoefficient, linearSourceCoefficient,
                       diffusionCoefficient, duDtCoefficient, scaleByCellVolume));
        MAKE_PTR_ARGS(ParabolicBoxDomainPdeModifier<2>, p_pde_modifier,
                      (p_pde, p_zero_bc, false, p_cuboid, 0.5));
        p_pde_modifier->SetDependentVariableName("concentration");
        p_pde_modifier->SetBcsOnBoxBoundary(true);
        simulator.AddSimulationModifier(p_pde_modifier);

        c_vector<double,2> sphere_centre = zero_vector<double>(2);
        double sphere_radius = 3.0;
        double maximum_distance = 1.0;
        MAKE_PTR_ARGS(SphereGeometryBoundaryCondition<2>, p_sphere_boundary,
                      (&population, sphere_centre, sphere_radius, maximum_distance));
        simulator.AddCellPopulationBoundaryCondition(p_sphere_boundary);

        simulator.Solve();

        TS_ASSERT_LESS_THAN(population.GetNumNodes(), 100u);
        for (unsigned node_index=0; node_index<population.GetNumNodes(); node_index++)
        {
            c_vector<double,2> location = population.GetNode(node_index)->rGetLocation();
            double radius_squared = location[0]*location[0] + location[1]*location[1];
            // SphereGeometryBoundaryCondition keeps cells within maximum_distance
            // of the circle surface, i.e. radius <= sphere_radius + maximum_distance = 4
            TS_ASSERT_LESS_THAN_EQUALS(radius_squared, 16.01);
        }
    }
};

#endif // TESTNODEBASEDPDECIRCULARDOMAIN_ATHEROSCLEROSIS_HPP_
