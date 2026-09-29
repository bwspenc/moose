//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "VolumeWeightedWeibull.h"

registerMooseObject("SolidMechanicsApp", VolumeWeightedWeibull);

InputParameters
VolumeWeightedWeibull::validParams()
{
  InputParameters params = RandomICBase::validParams();
  params.addParam<bool>("enable_volume_weighting", true, "Whether the volume-weighting correction should be applied");
  params.addParam<Real>("reference_volume", "Reference volume (of a test specimen)");
  params.addRequiredParam<Real>("weibull_modulus", "Weibull modulus");
  params.addRequiredParam<Real>(
      "median",
      "Median value of property measured in a specimen of volume equal to reference_volume");
  params.addClassDescription("Initialize a variable with randomly generated numbers following "
                             "a volume-weighted Weibull distribution");
  return params;
}

VolumeWeightedWeibull::VolumeWeightedWeibull(const InputParameters & parameters)
  : RandomICBase(parameters),
    _enable_volume_weighting(getParam<bool>("enable_volume_weighting")),
    _weibull_modulus(getParam<Real>("weibull_modulus")),
    _median(getParam<Real>("median"))
{
  if (_enable_volume_weighting)
  {
    if (!isParamSetByUser("reference_volume"))
      paramError("reference_volume", "Must be prescribed if 'enable_volume_weighting' is true");
    _reference_volume = getParam<Real>("reference_volume");
  }
  else if (isParamSetByUser("reference_volume"))
    paramError("reference_volume", "Must not be prescribed if 'enable_volume_weighting' is false");
}

Real
VolumeWeightedWeibull::value(const Point & /*p*/)
{
  if (_enable_volume_weighting)
    return _median * std::pow(_reference_volume * std::log(generateRandom()) /
                                  (_current_elem_volume * std::log(0.5)),
                              1.0 / _weibull_modulus);
  else
    return _median * std::pow(std::log(generateRandom()) / (std::log(0.5)),
                              1.0 / _weibull_modulus);
}
