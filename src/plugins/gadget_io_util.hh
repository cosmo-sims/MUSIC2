/*

 gadget_io_util.hh - helpers shared by the GADGET output plugins

 */

#ifndef GADGET_IO_UTIL_HH
#define GADGET_IO_UTIL_HH

#include <climits>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include "logger.hh"

namespace gadget_io
{

//! Fortran record markers of GADGET-2 files are 32-bit signed integers. Convert a
//! block size in bytes to a marker, or fail loudly if the block is too large.
inline int record_marker(size_t nbytes, const char *what)
{
	if (nbytes > (size_t)INT_MAX)
	{
		music::elog.Print("GADGET output: the %s block of a file would be %llu bytes, but record markers are 32-bit (max %d bytes).",
											what, (unsigned long long)nbytes, INT_MAX);
		music::elog.Print("GADGET output: increase \'gadget_num_files\' so that each block stays below 2 GiB.");
		throw std::runtime_error("GADGET output: block larger than 2 GiB, increase gadget_num_files");
	}
	return (int)nbytes;
}

//! Wrap a coordinate into the periodic box [0,L) and convert to the storage type.
//! The wrap is done in double precision (also for x < -L); after the conversion to
//! T a value that rounded up to L is mapped back to 0.
template <typename T>
inline T wrap_position(double x, double L)
{
	double y = fmod(x + L, L);
	if (y < 0.0)
		y += L;
	T f = (T)y;
	if ((double)f >= L)
		f = (T)0;
	return f;
}

} // namespace gadget_io

#endif
