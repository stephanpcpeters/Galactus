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

namespace beam2 {

  // Typespace definitions
  typedef pyublas::numpy_vector<double> double_vector;
  typedef pyublas::numpy_vector<long double> longdouble_vector;




  longdouble_vector convolve(longdouble_vector in, longdouble_vector out, longdouble_vector kernel)
  {

    // Maximal values
    int xmax = in.dims()[0];
    int ymax = in.dims()[1];
    int kmax = kernel.dims()[0];

    // Buffer for values between row and column smoothing
    long double* temp = new long double[xmax*ymax];

    // Pointers
    long double* inptr     = in.data().begin();
    long double* outptr    = out.data().begin();
    long double* kernelptr = kernel.data().begin();


    // Define
    int xi, yi, ki, index1, index2, index3, a;
      
      // Iterate over the rows (y-axis)
#pragma omg parallel for shared(temp,xmax,ymax,inptr,kernelptr,kmax) private(index1,ki,yi,a)
      for (xi = 0; xi < xmax; xi++){
	  for (yi = 0; yi < ymax; yi++){
	    
	    // Index in the input cube
	    index1 = xi * ymax + yi;
	    temp[index1] = 0;
	    
	    // Iterate over the kernel
	    for (ki = 0; ki < kmax; ki++){
	      
	      a = yi - ki + kmax/2;

	      if (a >= 0 && a < ymax){
		temp[index1] += inptr[xi * ymax + a] * kernelptr[ki];
	      }
	    }

	  }
	}

#pragma omg parallel for shared(temp,xmax,ymax,outptr,kernelptr,kmax) private(index1,ki,yi,a)	   
	     
       for (xi = 0; xi < xmax; xi++){
	   for (yi = 0; yi < ymax; yi++){
	    
	     // Index in the input cube
	     index1 = xi * ymax + yi;
	     
	     // Iterate over the kernel
	     for (ki = 0; ki < kmax; ki++){

	       a = (xi - ki + kmax/2);
	       if (a >= 0 && a < xmax){
		 outptr[index1] += temp[a * ymax + yi] * kernelptr[ki];
	      }
	    }

	  }
	}
    
    return out;
  }

}

// Module ======================================================================
BOOST_PYTHON_MODULE(beam2)
{
  def("convolve", beam2::convolve);
}
