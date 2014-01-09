// Boost Includes ==============================================================
//#define PYUBLAS_HAVE_BOOST_BINDINGS
#include <cmath>
#include <stdlib.h>
#include <iostream>
#include <boost/python.hpp>
#include <boost/python/numeric.hpp>
#include <boost/cstdint.hpp>
#include <boost/python/suite/indexing/vector_indexing_suite.hpp>
#include <pyublas/numpy.hpp>
#include <list>
#include <stdio.h>
#include <vector>
#include <complex>
//#include <numeric>

using namespace boost::python;


namespace integrator2 {

  // Typespace definitions
  typedef pyublas::numpy_vector<double> double_vector;
  typedef pyublas::numpy_vector<long double> longdouble_vector;




  void integrate_tau(double_vector density, 
			      double_vector v_obs,
			      double_vector sigma,
			      double v_min,
			      int v_n,
			      double v_delta,
			      double cm_per_pixel,
			      double_vector T_spin,
			      longdouble_vector tau,
			      longdouble_vector temperatures, 
			      double_vector mask)
  {

    {
    // Pi
    double pi = acos(-1.0L);


    // Maximal values
    int xmax = density.dims()[0] ;
    int ymax = density.dims()[1] ;
    int zmax = density.dims()[2] ;


    // Pointers
    double* vobsptr              = v_obs.data().begin();
    long double* tauptr          = tau.data().begin();
    double* sigmaptr             = sigma.data().begin();
    double* densityptr           = density.data().begin();
    double* Tspinptr             = T_spin.data().begin();
    long double* temperaturesptr = temperatures.data().begin();
    double* maskptr    = mask.data().begin();

    // Calculate the stepsize
    float dvi_delta = 1;
    float dvimax    = ceil(v_delta / dvi_delta);
    dvi_delta       = v_delta / dvimax;
    int index;

    // Precalcs
    // sigma -> 2*sigma**2
    double* sigmatwo = new double[xmax*ymax*zmax];
    #pragma omp parallel for shared(xmax,ymax,zmax,sigmaptr, sigmatwo) private(index) num_threads(4)
    for (index = 0; index < (xmax * ymax * zmax); index++){
      if (sigmaptr[index] > 0) {
	  sigmatwo[index] = 2 * sigmaptr[index] * sigmaptr[index];
	}
      else
	{
	  sigmatwo[index] = 0;
	}
    }


    // Precalcs
    // sigma -> 2*sigma**2
    double* precalc = new double[xmax*ymax*zmax];
    #pragma omp parallel for shared(xmax,ymax,zmax,densityptr,precalc, Tspinptr, sigmaptr) private(index) num_threads(4)
    for (index = 0; index < (xmax * ymax * zmax); index++){
      if ((densityptr[index]) > 0 && (sigmaptr[index] > 0)){
	precalc[index] = -2.190e-19 * densityptr[index] / Tspinptr[index] / (sigmaptr[index]);
      }
      else
	{
	  precalc[index] = 0;
	}
    }




    // Variables used further on
    float v;
    double T;
    double tau1;
    double tau2;
    int pos;
    int xi, yi,vi,dvi,zi;

    // Maxiloop, engage!
    #pragma omp parallel for shared(xmax,ymax,zmax,v_delta,v_min,dvi_delta,sigmaptr,vobsptr,sigmatwo,Tspinptr,densityptr,v_n, dvimax,temperaturesptr,maskptr) private(pos,index,tau1,tau2,xi,yi,vi,dvi,v,T,zi)  num_threads(4)
    for (xi = 0; xi < xmax; xi++){
      for (yi = 0; yi < ymax; yi++){
	for (vi = 0; vi < v_n; vi++){

	  // Buffer
	  T = 0;

	  // Position in the radio cube
	  pos = vi * xmax * ymax + xi * ymax + yi;

	  // Check if we need this position
	  if (maskptr[pos] == 1){

	    for (dvi = 0; dvi < dvimax; dvi++){

	      // The current velocity we are calculating for
	      v = v_min + vi * v_delta + dvi * dvi_delta + dvi_delta / 2;

	      for (zi = 0; zi < zmax; zi++){

		// Index
		index = xi * ymax * zmax + yi * zmax + zi;
		
		// If this would actually matter (so skip zeros)
		if (precalc[index] != 0.0){
		
		  // Calculate the absorption
		  tau2 = exp(precalc[index] * exp(-1 * pow(v-vobsptr[index],2) / sigmatwo[index]));
		

		  // Radiative transfer (no sub pixel thing here)
		  T = tau2 * T + Tspinptr[index] * (1 - tau2);
		}
		
	      }
	    }

	    // Add this step to the total
	    temperaturesptr[pos] += T * dvi_delta;
	    
	  }
	}
      }
    }
    delete [] sigmatwo;
    delete [] precalc;
    }

    return;

  }

  // =======================================================================================================

  // noabsorption function
  void integrate_noabsorption(double_vector density, 
			      double_vector v_obs,
			      double_vector sigma,
			      double v_min,
			      int v_n,
			      double v_delta,
			      long double cm_per_pixel,
			      longdouble_vector result, 
			      double_vector mask)
  {
    {
    // Maximal values
    int xmax = density.dims()[0] ;
    int ymax = density.dims()[1] ;
    int zmax = density.dims()[2] ;

    // Pointers
    double* vobsptr    = v_obs.data().begin();
    long double* resultsptr = result.data().begin();
    double* sigmaptr   = sigma.data().begin();
    double* densityptr = density.data().begin();
    double* maskptr    = mask.data().begin();

    // Dummy variables
    long double v1, v2;
    double cm_per_pixel_half = 0.5 * cm_per_pixel;
    int xi,yi,zi,vi,i,j,pos;

    long double erf1, erf2;

    float sqrttwo = sqrt(2);

    #pragma omp parallel for private(erf1,erf2,v1,v2,xi,yi,zi,i,pos) shared(v_delta,v_min, xmax, ymax, zmax,sigmaptr,vobsptr,resultsptr,densityptr,v_n, maskptr)  num_threads(4)
    for (vi = 0; vi < v_n; vi++){
      
      // Current velocity borders
      v1 = v_min + vi * v_delta - v_delta / 2.;
      v2 = v1 + v_delta;


      for (xi = 0; xi < xmax; xi++){
	for (yi = 0; yi < ymax; yi++){
	  for (zi = 0; zi < zmax; zi++){

	    // Get the right position
	    i = xi * ymax * zmax + yi * zmax + zi;
	    pos = vi * xmax * ymax + xi * ymax + yi;

	    // Get sigma 
	    //if (sigmaptr[i] > 0.5){
	    if (maskptr[pos] == 1){
	      if (sigmaptr[i] > 0.0 and densityptr[i] > 0.0){


		erf1 = v2 - vobsptr[i];
		erf1 = erf1 / sigmaptr[i];
		erf2 = v1 - vobsptr[i];
		erf2 = erf2 / sigmaptr[i];
		

		// Everything in one go, quickest by far
	        resultsptr[pos] += (erf(erf1) - erf(erf2)) * densityptr[i]; 
	      
	      }
	    }
	  }
	}
      }
    }

    // multiply by cm_per_pixel_half
    #pragma omp parallel for shared(cm_per_pixel_half,xmax,ymax) private(xi,yi) num_threads(4)
    for (vi = 0; vi < v_n; vi++){
      for (xi = 0; xi < xmax; xi++){
	for (yi = 0; yi < ymax; yi++){
	  result[vi*xmax*ymax + xi*ymax + yi] *= cm_per_pixel_half;
	}
      }
    }

    }
    return;
  }


}

// Module ======================================================================
BOOST_PYTHON_MODULE(integrator2)
{
	def("integrate_noabsorption", integrator2::integrate_noabsorption);
	def("integrate_tau", integrator2::integrate_tau);
}
