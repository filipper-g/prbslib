#include "prbsgen.hpp"
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include <bitset>
#include <stdexcept>
#include <vector>
#include <cstdint>

namespace py = pybind11;

constexpr size_t SEED_BITS = 512;

// -----------------------------
// convert numpy uint8 <-> bitset
// -----------------------------

static std::bitset<SEED_BITS> bits_to_bitset512(const uint8_t* data, size_t n) {
	std::bitset<SEED_BITS> b{0};

	size_t m = std::min(n, SEED_BITS);

	for (size_t i = 0; i < m; ++i)
		b[i] = data[i] & 1;

	return b;
}

static py::array_t<uint8_t> bitset512_to_bits(const std::bitset<512> &bits,uint16_t prbsN) {
	py::array_t<uint8_t> out(prbsN);
	auto buf = out.mutable_unchecked<1>();

	for (size_t i = 0; i < prbsN ; i++) 
		buf(i) = bits[i];

	return out;
}

// -----------------------------
// convert vector <-> numpy uint8 (individual bits)
// -----------------------------

static py::array_t<uint8_t> vector_to_numpy_bits(const std::vector<uint64_t>& v) {
	const size_t n = v.size() * 64;

	py::array_t<uint8_t> out(n);
	auto buf = out.mutable_unchecked<1>();

	for (size_t i = 0; i < v.size(); ++i) {
		uint64_t x = v[i];

		for (int b = 0; b < 64; ++b) {
			buf(i * 64 + b) = (x >> (63-b)) & 1;
		}
	}

	return out;
}

static std::vector<uint64_t> bits_to_vector(const uint8_t* data, size_t n) {
	uint64_t blocks = n/64;
	std::vector<uint64_t> out(blocks);
	for(size_t i=0;i<blocks;i++) {
		for(size_t j = 0; j < 64; j++) {
			out[i] = (out[i] << 1) | data[i*64+j];
		}
	}
	return out;
}

// -----------------------------
// PYBIND WRAPPERS
// -----------------------------
py::array_t<uint8_t> prbsgen_wrapped_py(
		uint16_t prbsN,
		uint64_t length,
		py::array_t<uint8_t> seed_bits,
		uint64_t offset,
		uint8_t subtype)
{
	if (seed_bits.ndim() != 1)
		throw std::runtime_error("seed must be 1D uint8 array");

	auto buf = seed_bits.unchecked<1>();

	if (buf.shape(0) != prbsN)
		throw std::runtime_error("seed length must be equal to prbsN");

	std::bitset<512> seed =
		bits_to_bitset512(buf.data(0), buf.shape(0));

	std::vector<uint64_t> result =
		prbsgen_wrapped(prbsN, length, seed, offset, subtype);

	//  return bit-level uint8 array
	return vector_to_numpy_bits(result);
}

py::array_t<uint8_t> find_seed_py(
		uint16_t prbsN, 
		py::array_t<uint8_t> startseed,
		uint8_t subtype,
		py::array_t<uint8_t> matchseq,
		double threshold,
		uint8_t maxerrs) 
{
	if (startseed.ndim() != 1)
		throw std::runtime_error("seed must be 1D uint8 array");

	auto buf_seed = startseed.unchecked<1>();

	if (buf_seed.shape(0) != prbsN)
		throw std::runtime_error("seed length must be equal to prbsN");

	std::bitset<512> seed_bitset = bits_to_bitset512(buf_seed.data(0), buf_seed.shape(0));

	if (matchseq.ndim() != 1)
		throw std::runtime_error("matchseq must be 1D uint8 array");

	auto buf_seq = matchseq.unchecked<1>();

	std::vector<uint64_t> matchseq_64 = bits_to_vector(buf_seq.data(0),buf_seq.shape(0));

	//auto numpy_bits = vector_to_numpy_bits(matchseq_64);

	std::bitset<512> result_seed = find_seed(prbsN,seed_bitset,subtype,matchseq_64,threshold,maxerrs);

	return bitset512_to_bits(result_seed,prbsN);
}

py::array_t<int16_t> get_polynomial_powers_py(uint16_t prbsN, uint8_t subtype) {

	std::vector<int16_t> powers = get_polynomial_powers(prbsN,subtype);

	py::array_t<int16_t> out(powers.size());
	auto buf = out.mutable_unchecked<1>();

	for (size_t i = 0; i < powers.size(); i++) 
		buf(i) = powers[i];

	return out;
}

py::tuple find_prbs_py(
		py::array_t<int16_t> prbstypes,
		py::array_t<uint8_t> startseed,
		py::array_t<uint8_t> matchseq,
		double threshold,
		uint8_t maxerrs)
{
	// ----- prbstypes -----
	if (prbstypes.ndim() != 2 || prbstypes.shape(1) != 2)
		throw std::runtime_error("prbstypes must have shape (n,2)");

	auto buf_types = prbstypes.unchecked<2>();

	std::vector<std::pair<uint16_t,uint8_t>> types;
	types.reserve(buf_types.shape(0));

	uint16_t longest_prbs = 0;
	for (size_t i = 0; i < buf_types.shape(0); ++i) {

		if (buf_types(i,0) > longest_prbs)
			longest_prbs = buf_types(i,0);

		types.emplace_back(
				static_cast<uint16_t>(buf_types(i,0)),
				static_cast<uint8_t>(buf_types(i,1))
				);
	}

	// ----- seed -----
	if (startseed.ndim() != 1)
		throw std::runtime_error("startseed must be 1D");

	auto buf_seed = startseed.unchecked<1>();

	if (buf_seed.shape(0) != longest_prbs)
		throw std::runtime_error("startseed must be have the length of the largest prbsN");

	std::bitset<512> seed_bitset =
		bits_to_bitset512(buf_seed.data(0), buf_seed.shape(0));

	// ----- match sequence -----
	if (matchseq.ndim() != 1)
		throw std::runtime_error("matchseq must be 1D");

	auto buf_seq = matchseq.unchecked<1>();

	std::vector<uint64_t> matchseq_64 =
		bits_to_vector(buf_seq.data(0), buf_seq.shape(0));

	// ----- call C++ function -----
	auto result = find_prbs(
			types,
			seed_bitset,
			matchseq_64,
			threshold,
			maxerrs);

	return py::make_tuple(
			bitset512_to_bits(result.first, result.second.first),
			result.second.first,
			result.second.second);
}

// -----------------------------
// module definition
// -----------------------------
PYBIND11_MODULE(prbs, m) {
	m.doc() = "PRBS generator module";

	m.def("prbsgen",
			&prbsgen_wrapped_py,
			py::arg("prbsN"),
			py::arg("length"),
			py::arg("seed"),
			py::arg("offset"),
			py::arg("subtype"));

	m.def("find_seed",
			&find_seed_py,
			py::arg("prbsN"),
			py::arg("startseed"),
			py::arg("subtype"),
			py::arg("matchseq"),
			py::arg("threshold"),
			py::arg("maxerrs"));

	m.def("get_polynomial_powers",
			&get_polynomial_powers_py,
			py::arg("prbsN"),
			py::arg("subtype"));

	m.def("find_prbs",
			&find_prbs_py,
			py::arg("prbstypes"),
			py::arg("startseed"),
			py::arg("matchseq"),
			py::arg("threshold"),
			py::arg("maxerrs"));
}

