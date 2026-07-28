// Gaussian low pass filter

#include "GaussFIR.h"

namespace PathSim {

static constexpr double SQRT2PI = 2.506628274631000502415765284811;
static constexpr double PI2     = 6.283185307179586476925286766559;
static constexpr double SQRT2 	= 1.4142135623730950488016887242097;

// constant determines accuracy of Gaussian LPFIR.
// larger number makes FIR longer but more accurate
// This value is good to about -50 dB
static constexpr double K_GAUSSIAN = 1.4;

// Gaussian (Normal) distribution function.
static inline double dnorm(double x, double mu, double sigma) 
{ 
	return (1.0/(SQRT2PI*sigma))*exp((-1.0/(2.0*sigma*sigma))*(x-mu)*(x-mu));
}

// Calculate length and FIR coefficients for a Gaussian shaped low pass filter.
//
// F2sig is the two-sigma width of the target Doppler POWER spectrum of the
// fading process (the Watterson / ITU-R F.1487 "frequency spread" convention:
// the tap-gain process must have a Gaussian power spectral density whose
// 2-sigma width is the specified Doppler spread).
//
// NOTE for reimplementers: the power spectral density of filtered white noise
// is |H(f)|^2, so this filter's AMPLITUDE response must be the SQUARE ROOT of
// the target Gaussian PSD -- itself Gaussian-shaped, but sqrt(2) wider. That
// is where the SQRT2 in the sigma expression below comes from:
//
//   impulse response   sigma_t = Fs*sqrt(2) / (2*pi*F2sig)   [samples]
//   amplitude |H(f)|   Gaussian with sigma_f = F2sig/sqrt(2)
//   power |H(f)|^2     Gaussian with sigma   = F2sig/2   (2-sigma = F2sig)
//
// Dropping the sqrt(2) -- i.e. treating the target power spectrum as the
// amplitude response -- narrows the realized Doppler spread to ~0.71x the
// specified value. This is a real reimplementation trap: the prose in the
// original PathSim technical guide (section 4.1.5) describes "a Gaussian
// shaped low pass filter" without calling out the square root, and at least
// one downstream reimplementation inherited a narrowed spread that way.
void GaussFIR::init(double Fs, double F2sig)
{
	double sigma   = (Fs * SQRT2) / (PI2 * F2sig);
	m_fir_len = int(0.5 + K_GAUSSIAN * Fs / F2sig);
	if (! (m_fir_len & 1))
		// make FIR length odd
		++ m_fir_len;
	// Allocate buffer and Coefficient memory based on calculated FIR length.
    m_coef.assign(m_fir_len * 2, 0.);
    m_data.assign(m_fir_len, cmplx());
	// generate the scaled Gaussian shaped impulse response	to create a 0 dB
	//   passband LP filter with a 2 Sigma frequency bandwidth.
	int index = - (m_fir_len - 1) / 2;
	double norm = (1.0 / (SQRT2PI * sigma)) / dnorm(0.0, 0.0, sigma);
	for (int i = 0; i < m_fir_len; ++ i, ++ index) {
		m_coef[i] = norm * dnorm(index, 0.0, sigma);
		// make duplicate for flat FIR
		m_coef[i + m_fir_len] = m_coef[i];
	}
	// used for flat FIR implementation
	m_data_ptr = m_fir_len - 1;
}

// Calculate complex Gaussian FIR filter iteration for one sample.
cmplx GaussFIR::apply(const cmplx in)
{
	m_data[m_data_ptr] = in;
	cmplx acc{ 0., 0. };
    const double *coeff = m_coef.data() + m_fir_len - m_data_ptr;
	for (int i = 0; i < m_fir_len; ++ i, ++ coeff)
		// Filter each vector component by a Gaussian kernel.
        acc += m_data[i] * *coeff;
	if (-- m_data_ptr < 0)
		m_data_ptr += m_fir_len;
	return acc;
}

} // namespace PathSim
