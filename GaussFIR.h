// Gaussian low pass filter used to shape the Doppler (fading) spectrum.
// Its amplitude response is the SQUARE ROOT of the target Gaussian power
// spectrum (the sqrt(2) in the sigma constant) -- see the note above
// GaussFIR::init() in GaussFIR.cpp before reusing this design elsewhere.

#ifndef PATHSIM_GAUSS_FIR_HPP
#define PATHSIM_GAUSS_FIR_HPP

#include <math.h>
#include <vector>
#include "cmplx.h"

namespace PathSim {

class GaussFIR
{
public:
	void 	init(double Fs, double F2sig);
	cmplx 	apply(const cmplx in);

private:
	// Gaussian filter coefficients, repeated so that the filter ptr does not have to roll over.
	std::vector<double> m_coef;
	// Lenght of the FIR filter
	int					m_fir_len;
	// Circular queue of filtered samples.
	std::vector<cmplx> 	m_data;
	int 				m_data_ptr { 0 };
};

} // namespace PathSim

#endif // PATHSIM_GAUSS_FIR_HPP
