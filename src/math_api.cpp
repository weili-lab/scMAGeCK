/*
 *  math_api.cpp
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

#include <math.h>
#include "math_api.h"

//Compute logarithm of Gamma function. flag=0, no error; flag=1, x<=0
static double LogGamma(double x, int *flag);

//Compute incomplete beta function ratio
static double betain(double x, double p, double q, double beta, int *ifault);

//BTreeSearchingF: Searching value in array, which was organized in ascending order previously
int  bTreeSearchingF(double value, double *a, int lo, int hi)
{
	if (value<=a[lo])
	{
		return lo;
	}
	
	if (value>=a[hi])
	{
		return hi;
	}
	
	if (hi-lo<=1)
	{
		if (fabs(a[hi]-value)>fabs(a[lo]-value))
		{
			return lo;
		}
		else
		{
			return hi;
		}
	}
	
	if (value>=a[(lo+hi)/2])
	{
		return bTreeSearchingF(value, a, (lo+hi)/2, hi);
	}
	else
	{
		return bTreeSearchingF(value, a,  lo, (lo+hi)/2);
	}
}

static double LogGamma(double x, int *flag)
{
	double f;
	double value;
	double y;
	double z;
	
	if (x<=0.0)
	{
		*flag = 1;
		return 0.0;
	}
	
	*flag = 0;
	y = x;
	
	if (x < 7.0)
	{
		f = 1.0;
		z = y;
		
		while (z < 7.0)
		{
			f = f * z;
			z = z + 1.0;
		}
		y = z;
		f = - log (f);
	}
	else
	{
		f = 0.0;
	}
	
	z = 1.0 / y / y;
	
	value = f + ( y - 0.5 ) * log ( y ) - y
    + 0.918938533204673 +
    (((
	   - 0.000595238095238   * z
	   + 0.000793650793651 ) * z
	  - 0.002777777777778 ) * z
	 + 0.083333333333333 ) / y;
	
	return value;
}

static double betain ( double x, double p, double q, double beta, int *ifault )
{
	double acu = 0.1E-14;
	double ai;
	double cx;
	int indx;
	int ns;
	double pp;
	double psq;
	double qq;
	double rx;
	double temp;
	double term;
	double value;
	double xx;
	
	value = x;
	*ifault = 0;
	/*
	 Check the input arguments.
	 */
	if ( p <= 0.0 || q <= 0.0 )
	{
		*ifault = 1;
		return value;
	}
	
	if ( x < 0.0 || 1.0 < x )
	{
		*ifault = 2;
		return value;
	}
	/*
	 Special cases.
	 */
	if ( x == 0.0 || x == 1.0 )
	{
		return value;
	}
	/*
	 Change tail if necessary and determine S.
	 */
	psq = p + q;
	cx = 1.0 - x;
	
	if ( p < psq * x )
	{
		xx = cx;
		cx = x;
		pp = q;
		qq = p;
		indx = 1;
	}
	else
	{
		xx = x;
		pp = p;
		qq = q;
		indx = 0;
	}
	
	term = 1.0;
	ai = 1.0;
	value = 1.0;
	ns = ( int ) ( qq + cx * psq );
	/*
	 Use the Soper reduction formula.
	 */
	rx = xx / cx;
	temp = qq - ai;
	if ( ns == 0 )
	{
		rx = xx;
	}
	
	for ( ; ; )
	{
		term = term * temp * rx / ( pp + ai );
		value = value + term;
		temp = fabs( term );
		
		if ( temp <= acu && temp <= acu * value )
		{
			value = value * exp ( pp * log ( xx )
								 + ( qq - 1.0 ) * log ( cx ) - beta ) / pp;
			
			if ( indx )
			{
				value = 1.0 - value;
			}
			break;
		}
		
		ai = ai + 1.0;
		ns = ns - 1;
		
		if ( 0 <= ns )
		{
			temp = qq - ai;
			if ( ns == 0 )
			{
				rx = xx;
			}
		}
		else
		{
			temp = psq;
			psq = psq + 1.0;
		}
	}
	
	return value;
}

//Compute CDF of a non-central beta distribution. when lambda is 0.0, it's cpf of beta distribution
double BetaNoncentralCdf ( double a, double b, double lambda, double x, double error_max )
{
	double beta_log;
	double bi;
	double bj;
	int i;
	int ifault;
	double p_sum;
	double pb_sum;
	double pi;
	double pj;
	double si;
	double sj;
	double value;
	
	i = 0;
	pi = exp ( - lambda / 2.0 );
	
	beta_log = LogGamma ( a, &ifault )
	+ LogGamma ( b, &ifault )
	- LogGamma ( a + b, &ifault );
	
	bi = betain ( x, a, b, beta_log, &ifault );
	
	si = exp (
			  a * log ( x )
			  + b * log ( 1.0 - x )
			  - beta_log
			  - log ( a ) );
	
	p_sum = pi;
	pb_sum = pi * bi;
	
	while ( p_sum < 1.0 - error_max )
	{
		pj = pi;
		bj = bi;
		sj = si;
		
		i = i + 1;
		pi = 0.5 * lambda * pj / ( double ) ( i );
		bi = bj - sj;
		si = x * ( a + b + i - 1 ) * sj / ( a + i );
		
		p_sum = p_sum + pi;
		pb_sum = pb_sum + pi * bi;
	}
	
	value = pb_sum;
	
	return value;
}
