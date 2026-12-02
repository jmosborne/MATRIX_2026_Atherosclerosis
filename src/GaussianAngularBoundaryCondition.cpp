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

#include "GaussianAngularBoundaryCondition.hpp"

#include <cassert>
#include <cmath>

#include "Exception.hpp"

template<unsigned SPACE_DIM>
GaussianAngularBoundaryCondition<SPACE_DIM>::GaussianAngularBoundaryCondition(double amplitude,
                                                                              double centreAngle,
                                                                              double sigma)
    : AbstractBoundaryCondition<SPACE_DIM>(),
      mAmplitude(amplitude),
      mCentreAngle(centreAngle),
      mSigma(sigma),
      mCentre(zero_vector<double>(SPACE_DIM)),
      mUseAxialProfile(false),
      mAxialCentre(0.0),
      mAxialSigma(1.0)
{
    assert(sigma > 0.0);
}

template<unsigned SPACE_DIM>
void GaussianAngularBoundaryCondition<SPACE_DIM>::SetCentre(const c_vector<double, SPACE_DIM>& rCentre)
{
    mCentre = rCentre;
}

template<unsigned SPACE_DIM>
void GaussianAngularBoundaryCondition<SPACE_DIM>::SetAxialProfile(double axialCentre, double axialSigma)
{
    if (SPACE_DIM != 3)
    {
        EXCEPTION("An axial profile is only valid in 3D");
    }
    if (axialSigma <= 0.0)
    {
        EXCEPTION("Axial standard deviation must be positive");
    }
    mUseAxialProfile = true;
    mAxialCentre = axialCentre;
    mAxialSigma = axialSigma;
}

template<unsigned SPACE_DIM>
double GaussianAngularBoundaryCondition<SPACE_DIM>::GetValue(const ChastePoint<SPACE_DIM>& rX) const
{
    if constexpr (SPACE_DIM >= 2)
    {
        double theta = atan2(rX[1] - mCentre[1], rX[0] - mCentre[0]);

        // Wrap the angular difference to [-pi, pi] so the condition is periodic
        double d_theta = atan2(sin(theta - mCentreAngle), cos(theta - mCentreAngle));

        double value = mAmplitude * exp(-d_theta*d_theta / (2.0*mSigma*mSigma));

        if constexpr (SPACE_DIM == 3)
        {
            if (mUseAxialProfile)
            {
                double d_z = rX[2] - mAxialCentre;
                value *= exp(-d_z*d_z / (2.0*mAxialSigma*mAxialSigma));
            }
        }
        return value;
    }
    else
    {
        NEVER_REACHED;
    }
}

// Explicit instantiation
template class GaussianAngularBoundaryCondition<1>;
template class GaussianAngularBoundaryCondition<2>;
template class GaussianAngularBoundaryCondition<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(GaussianAngularBoundaryCondition)
