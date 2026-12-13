/*
 *  math_api.h
 *  RegulatorPrediction
 *
 *  Created by Han Xu on 3/4/13.
 *  Copyright 2013 Dana-Farber Cancer Institute.
 *
 *  Part of MAGeCK (https://sourceforge.net/projects/mageck/), which is
 *  released under the BSD license. Distributed with scMAGeCK under the
 *  BSD 2-Clause License; see the LICENSE file of the scMAGeCK package.
 *
 */

#ifndef MATH_API_H
#define MATH_API_H

//BTreeSearchingF: Searching value in array, which was organized in ascending order previously
int  bTreeSearchingF(double value, double *a, int lo, int hi);

//Compute CDF of a non-central beta distribution. when lambda is 0.0, it's cpf of beta distribution
double BetaNoncentralCdf(double a, double b, double lambda, double x, double error_max);

#endif
