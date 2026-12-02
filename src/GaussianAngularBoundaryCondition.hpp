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

#ifndef GAUSSIANANGULARBOUNDARYCONDITION_HPP_
#define GAUSSIANANGULARBOUNDARYCONDITION_HPP_

#include "AbstractBoundaryCondition.hpp"

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>

/**
 * A boundary condition whose value is a Gaussian function of the polar angle theta
 * (measured about a settable centre, defaulting to the origin):
 *
 *     u(theta) = amplitude * exp(-(theta - centreAngle)^2 / (2 sigma^2))
 *
 * where theta = atan2(y - cy, x - cx) and the angular difference is wrapped to
 * [-pi, pi], so the condition is periodic in theta.
 *
 * In 3D an optional axial profile may be added with SetAxialProfile(), giving a
 * patch localised in both theta and z:
 *
 *     u(theta, z) = amplitude * exp(-(theta - centreAngle)^2 / (2 sigma^2))
 *                             * exp(-(z - axialCentre)^2 / (2 axialSigma^2))
 *
 * Without it, the condition is independent of z (a stripe along the axis).
 *
 * Only valid for SPACE_DIM >= 2.
 */
template<unsigned SPACE_DIM>
class GaussianAngularBoundaryCondition : public AbstractBoundaryCondition<SPACE_DIM>
{
private:

    /** Peak value of the Gaussian (default 1.0). */
    double mAmplitude;

    /** Angle (in radians) at which the Gaussian is centred (default 0.0). */
    double mCentreAngle;

    /** Standard deviation of the Gaussian in radians (default 0.5). */
    double mSigma;

    /** Spatial centre about which theta is measured (defaults to the origin). */
    c_vector<double, SPACE_DIM> mCentre;

    /** Whether an axial (z) Gaussian profile is applied (3D only; default false). */
    bool mUseAxialProfile;

    /** Axial coordinate at which the axial profile is centred. */
    double mAxialCentre;

    /** Standard deviation of the axial profile. */
    double mAxialSigma;

    /** Needed for serialization. */
    friend class boost::serialization::access;
    /**
     * Archive the member variables.
     *
     * @param archive  The boost archive.
     * @param version  The current version of this class.
     */
    template<class Archive>
    void serialize(Archive & archive, const unsigned int version)
    {
        archive & boost::serialization::base_object<AbstractBoundaryCondition<SPACE_DIM> >(*this);
        archive & mAmplitude;
        archive & mCentreAngle;
        archive & mSigma;
        for (unsigned i=0; i<SPACE_DIM; i++)
        {
            archive & mCentre[i];
        }
        archive & mUseAxialProfile;
        archive & mAxialCentre;
        archive & mAxialSigma;
    }

public:

    /**
     * Constructor.
     *
     * @param amplitude peak value of the Gaussian (defaults to 1.0)
     * @param centreAngle angle in radians at which the Gaussian is centred (defaults to 0.0)
     * @param sigma standard deviation in radians, must be positive (defaults to 0.5)
     */
    GaussianAngularBoundaryCondition(double amplitude=1.0,
                                     double centreAngle=0.0,
                                     double sigma=0.5);

    /**
     * Set mCentre.
     *
     * @param rCentre the spatial centre about which theta is measured
     */
    void SetCentre(const c_vector<double, SPACE_DIM>& rCentre);

    /**
     * Multiply the condition by a Gaussian in z (3D only).
     *
     * @param axialCentre axial coordinate at which the profile is centred
     * @param axialSigma standard deviation of the profile (must be positive)
     */
    void SetAxialProfile(double axialCentre, double axialSigma);

    /**
     * @param rX The point at which this boundary condition is to be evaluated.
     * @return The Gaussian-in-theta value at this point.
     */
    double GetValue(const ChastePoint<SPACE_DIM>& rX) const override;
};

#include "SerializationExportWrapper.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(GaussianAngularBoundaryCondition)

#endif /*GAUSSIANANGULARBOUNDARYCONDITION_HPP_*/
