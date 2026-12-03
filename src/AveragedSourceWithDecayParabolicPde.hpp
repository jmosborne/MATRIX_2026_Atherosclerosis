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

#ifndef AVERAGEDSOURCEWITHDECAYPARABOLICPDE_HPP_
#define AVERAGEDSOURCEWITHDECAYPARABOLICPDE_HPP_

#include "AveragedSourceParabolicPde.hpp"

/**
 * As AveragedSourceParabolicPde, with an additional uniform linear decay term:
 *
 *     du/dt = div(D grad u) + (a*u + b)*rho - k*u,
 *
 * where rho is the cell density averaged over each FE element (as in
 * AveragedSourceParabolicPde) and k >= 0 is the decay rate, which applies
 * everywhere in the domain whether or not cells are present.
 *
 * Like the rest of the source term, the decay is evaluated with the solution from
 * the start of each time step by SimpleLinearParabolicSolver, so k*dt should be small.
 *
 * Not archived.
 */
template<unsigned DIM>
class AveragedSourceWithDecayParabolicPde : public AveragedSourceParabolicPde<DIM>
{
private:

    /** Decay rate k. */
    double mDecayRate;

public:

    /**
     * Constructor.
     *
     * @param rCellPopulation reference to the cell population
     * @param constantSourceCoefficient the constant source coefficient b (per cell)
     * @param linearSourceCoefficient the linear source coefficient a (per cell)
     * @param diffusionCoefficient the diffusion coefficient D
     * @param duDtCoefficient the coefficient of du/dt
     * @param scaleByCellVolume whether to scale the cell density by cell volume
     * @param decayRate the uniform decay rate k (must be non-negative)
     */
    AveragedSourceWithDecayParabolicPde(AbstractCellPopulation<DIM,DIM>& rCellPopulation,
                                        double constantSourceCoefficient,
                                        double linearSourceCoefficient,
                                        double diffusionCoefficient,
                                        double duDtCoefficient,
                                        bool scaleByCellVolume,
                                        double decayRate);

    /** @return the decay rate k */
    double GetDecayRate() const;

    /**
     * Overridden ComputeSourceTerm() method: the averaged cell source minus k*u.
     *
     * @param rX the point at which to evaluate the source term
     * @param u the value of the dependent variable at the point
     * @param pElement the element containing the point
     * @return the source term
     */
    double ComputeSourceTerm(const ChastePoint<DIM>& rX,
                             double u,
                             Element<DIM,DIM>* pElement=nullptr) override;
};

#endif /*AVERAGEDSOURCEWITHDECAYPARABOLICPDE_HPP_*/
