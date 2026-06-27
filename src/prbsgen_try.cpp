#include "prbsparams.hpp"
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <sys/types.h>
#include <vector>

//#pragma unroll
//#pragma GCC unroll 64

template <int16_t Shift1, int16_t Shift2>
inline void prbs_step_subtype1(uint64_t &reg) {
	reg = (reg << 1) | (((reg >> Shift1) ^ (reg >> Shift2)) & 1);
};

template <uint16_t prbsN>
void prbsgen64_subtype1(std::vector<uint64_t> &seq,uint64_t seed,uint64_t offset) {
	uint64_t reg = seed;
	uint64_t length = seq.size();

	constexpr int16_t shift1 = prbsN - 1;
	constexpr int16_t shift2 = PRBS_subtype1_coeffs[prbsN] - 1;

	if constexpr (shift2 < 0) 
		return;

	for (uint64_t i = 0;i < offset; i++) {
		prbs_step_subtype1<shift1,shift2>(reg);			
	}

	for (uint64_t i = 0;i < length; i++) {
		#pragma unroll
		#pragma GCC unroll 64
		for (uint64_t j = 0;j<64;j++) {
			prbs_step_subtype1<shift1,shift2>(reg);			
		}
		seq[i]=reg;
	}
};

template <int16_t Shift1,int16_t Shift2,int16_t Shift3,int16_t Shift4>
inline void prbs_step_subtype2(uint64_t& reg) {
	reg = (reg << 1)
		| (((reg >> Shift1) ^ (reg >> Shift2) ^ (reg >> Shift3) ^ (reg >> Shift4)) & 1);
}

template <uint16_t prbsN>
void prbsgen64_subtype2(std::vector<uint64_t> &seq, uint64_t seed, uint64_t offset) {
	uint64_t reg = seed;
	uint64_t length = seq.size();

	constexpr int16_t shift1 = prbsN - 1;
	constexpr int16_t shift2 = PRBS_subtype2_coeffs[prbsN][0] - 1;
	constexpr int16_t shift3 = PRBS_subtype2_coeffs[prbsN][1] - 1;
	constexpr int16_t shift4 = PRBS_subtype2_coeffs[prbsN][2] - 1;

	if constexpr (shift4 < 0) 
		return;

	for (uint64_t i = 0; i < offset; ++i) {
		prbs_step_subtype2<shift1,shift2,shift3,shift4>(reg);
	}

	for (uint64_t i = 0; i < length; ++i) {
		#pragma unroll
		#pragma GCC unroll 64
		for (uint64_t j = 0; j < 64; ++j) {
			prbs_step_subtype2<shift1,shift2,shift3,shift4>(reg);
		}
		seq[i] = reg;
	}
}

template <int16_t Shift1,int16_t Shift2,int16_t Shift3,
			int16_t Shift4,int16_t Shift5,int16_t Shift6>
			inline void prbs_step_subtype3(uint64_t& reg) {
				reg = (reg << 1)
					| (((reg >> Shift1) ^ (reg >> Shift2) ^ (reg >> Shift3)
								^ (reg >> Shift4) ^ (reg >> Shift5) ^ (reg >> Shift6)) & 1);
			}

template <uint16_t prbsN>
void prbsgen64_subtype3(std::vector<uint64_t> &seq, uint64_t seed, uint64_t offset) {
	uint64_t reg = seed;
	uint64_t length = seq.size();

	constexpr int16_t shift1 = prbsN - 1;
	constexpr int16_t shift2 = PRBS_subtype3_coeffs[prbsN][0] - 1;
	constexpr int16_t shift3 = PRBS_subtype3_coeffs[prbsN][1] - 1;
	constexpr int16_t shift4 = PRBS_subtype3_coeffs[prbsN][2] - 1;
	constexpr int16_t shift5 = PRBS_subtype3_coeffs[prbsN][3] - 1;
	constexpr int16_t shift6 = PRBS_subtype3_coeffs[prbsN][4] - 1;

	if constexpr (shift6 < 0) 
		return;

	for (uint64_t i = 0; i < offset; ++i){
		prbs_step_subtype3<shift1,shift2,shift3,shift4,shift5,shift6>(reg);
	}

	for (uint64_t i = 0; i < length; ++i) {
		#pragma unroll
		#pragma GCC unroll 64
		for (uint64_t j = 0; j < 64; ++j) {
			prbs_step_subtype3<shift1,shift2,shift3,shift4,shift5,shift6>(reg);
		}
		seq[i] = reg;
	}
}

template <uint16_t bitsetsize>
inline uint64_t bitset_to_u64(const std::bitset<bitsetsize>& b) {
	uint64_t x = 0;

	for (int i = 0; i < 64; ++i)
		x |= static_cast<uint64_t>(b[i]) << i;

	return x;
}

template <uint16_t prbsN>
void prbsgenbitset_subtype1(std::vector<uint64_t> &seq, const std::bitset<prbsN> &seed, uint64_t offset) {
	std::bitset<prbsN> reg = seed;
	uint64_t length = seq.size();

	constexpr int16_t shift1 = prbsN -1;
	constexpr int16_t shift2 = PRBS_subtype1_coeffs[prbsN] - 1;

	if constexpr (shift2 < 0) 
		return;

	for (uint64_t i = 0; i< offset; i++) {
		bool bit = reg[shift1] ^ reg[shift2];
		reg <<= 1;
		reg[0] = bit;
	}

	for (uint64_t i = 0; i<length; i++) {
		#pragma unroll
		#pragma GCC unroll 64
		for (uint64_t j = 0; j < 64; j++) {
			bool bit = reg[shift1] ^ reg[shift2];
			reg <<= 1;
			reg[0] = bit;
		}
		seq[i] = bitset_to_u64<prbsN>(reg);	
	}
}


template <uint16_t prbsN>
void prbsgenbitset_subtype2(std::vector<uint64_t> &seq, const std::bitset<prbsN> &seed, uint64_t offset) {
	std::bitset<prbsN> reg = seed;
	uint64_t length = seq.size();

	constexpr int16_t shift1 = prbsN -1;
	constexpr int16_t shift2 = PRBS_subtype2_coeffs[prbsN][0] - 1;
	constexpr int16_t shift3 = PRBS_subtype2_coeffs[prbsN][1] - 1;
	constexpr int16_t shift4 = PRBS_subtype2_coeffs[prbsN][2] - 1;

	if constexpr (shift2 < 0) 
		return;

	for (uint64_t i = 0; i< offset; i++) {
		bool bit = reg[shift1] ^ reg[shift2] ^ reg[shift3] ^ reg[shift4];
		reg <<= 1;
		reg[0] = bit;
	}

	for (uint64_t i = 0; i<length; i++) {
		#pragma unroll
		#pragma GCC unroll 64
		for (uint64_t j = 0; j < 64; j++) {
			bool bit = reg[shift1] ^ reg[shift2] ^ reg[shift3] ^ reg[shift4];
			reg <<= 1;
			reg[0] = bit;
		}
		seq[i] = bitset_to_u64<prbsN>(reg);	
	}
}

template <uint16_t prbsN>
void prbsgenbitset_subtype3(std::vector<uint64_t> &seq,const std::bitset<prbsN> &seed, uint64_t offset) {
	std::bitset<prbsN> reg = seed;
	uint64_t length = seq.size();

	constexpr int16_t shift1 = prbsN - 1;
	constexpr int16_t shift2 = PRBS_subtype3_coeffs[prbsN][0] - 1;
	constexpr int16_t shift3 = PRBS_subtype3_coeffs[prbsN][1] - 1;
	constexpr int16_t shift4 = PRBS_subtype3_coeffs[prbsN][2] - 1;
	constexpr int16_t shift5 = PRBS_subtype3_coeffs[prbsN][3] - 1;
	constexpr int16_t shift6 = PRBS_subtype3_coeffs[prbsN][4] - 1;

	if constexpr (shift2 < 0) 
		return;

	for (uint64_t i = 0; i< offset; i++) {
		bool bit = reg[shift1] ^ reg[shift2] ^ reg[shift3] ^ reg[shift4] ^ reg[shift5] ^ reg[shift6];
		reg <<= 1;
		reg[0] = bit;
	}

	for (uint64_t i = 0; i<length; i++) {
		#pragma unroll
		#pragma GCC unroll 64
		for (uint64_t j = 0; j < 64; j++) {
			bool bit = reg[shift1] ^ reg[shift2] ^ reg[shift3] ^ reg[shift4] ^ reg[shift5] ^ reg[shift6];
			reg <<= 1;
			reg[0] = bit;
		}
		seq[i] = bitset_to_u64<prbsN>(reg);	
	}
}

template <size_t M, size_t N>
std::bitset<M> first_bits(const std::bitset<N>& b) {
	std::bitset<M> out;
	for (size_t i = 0; i < M; ++i)
		out[i] = b[i];
	return out;
}

template <uint16_t prbsN>
void prbsgen(std::vector<uint64_t> &seq, std::bitset<512> seed, uint64_t offset,uint8_t subtype) {
	if constexpr (prbsN <= 64) {
		uint64_t seed64 = bitset_to_u64<512>(seed);
		if (subtype == 1) {
			if constexpr (PRBS_subtype1_coeffs[prbsN] != -1)
				prbsgen64_subtype1<prbsN>(seq,seed64,offset);
		} else if (subtype == 2) {
			if constexpr (PRBS_subtype2_coeffs[prbsN][0] != -1)
				prbsgen64_subtype2<prbsN>(seq,seed64,offset);
		} else if (subtype == 3) {
			if constexpr (PRBS_subtype3_coeffs[prbsN][0] != -1)
				prbsgen64_subtype3<prbsN>(seq,seed64,offset);
		}
	} else if constexpr (prbsN < PRBS_subtype1_coeffs.size()) {
		std::bitset<prbsN> seed_sized = first_bits<prbsN,512>(seed);
		if (subtype == 1) {
			if constexpr (PRBS_subtype1_coeffs[prbsN] != -1)
				prbsgenbitset_subtype1<prbsN>(seq,seed_sized,offset);
		} else if (subtype == 2) {
			if constexpr (PRBS_subtype2_coeffs[prbsN][0] != -1)
				prbsgenbitset_subtype2<prbsN>(seq,seed_sized,offset);
		} else if (subtype == 3) {
			if constexpr (PRBS_subtype3_coeffs[prbsN][0] != -1)
				prbsgenbitset_subtype3<prbsN>(seq,seed_sized,offset);
		}
	}
}

using PrbsFn = void(*)(std::vector<uint64_t>&,std::bitset<512>,uint64_t,uint8_t);

template <std::size_t... Is>
constexpr auto make_prbs_table(std::index_sequence<Is...>) {
	return std::array<PrbsFn, sizeof...(Is)>{
		&prbsgen<Is>...
	};
}

constexpr auto prbs_table = make_prbs_table(std::make_index_sequence<PRBS_subtype1_coeffs.size()>{});

std::vector<uint64_t> prbsgen_wrapped(uint16_t prbsN,uint64_t length,std::bitset<512> seed,uint64_t offset,uint8_t subtype) {
	std::vector<uint64_t> out(length);
	prbs_table[prbsN](out,seed,offset,subtype);
	return out;
}

std::vector<uint64_t> prbsgen_wrapped(uint16_t prbsN,uint64_t length,uint64_t seed,uint64_t offset,uint8_t subtype) {
	std::bitset<512> bitseed(seed);
	std::vector<uint64_t> out(length);
	prbs_table[prbsN](out,bitseed,offset,subtype);
	return out;
}

inline void prbsgen_wrapped_inplace(uint16_t prbsN,std::vector<uint64_t> seq,std::bitset<512> seed,uint64_t offset,uint8_t subtype) {
	prbs_table[prbsN](seq,seed,offset,subtype);
}

inline uint64_t count_ones(uint64_t a) {
	uint64_t out = 0;
	for(int i = 0; i< 64; i++) {
		if ((a>>i)&0b1) out++; 
	}
	return out;
}

uint64_t get_biterrors(const std::vector<uint64_t> &a,const std::vector<uint64_t> &b) {
	if (a.size() != b.size()) return std::max(a.size()*64,b.size()*64);
	uint64_t out = 0;
	for (uint64_t i = 0; i < a.size(); i++) {
		out += count_ones(a[i] ^ b[i]);
	}	
	return out;
}

bool test_flips(
		uint16_t prbsN,
		std::bitset<512>& testseed,
		int flips_left,
		int next_bit,
		uint8_t subtype,
		const std::vector<uint64_t>& matchseq,
		uint64_t biterr_threshold,
		std::vector<uint64_t> &compare_seq) 
{
	if (flips_left == 0) {
		if(testseed.none()) return false;

		prbsgen_wrapped_inplace(prbsN, compare_seq, testseed, 0, subtype);

		uint64_t biterrs = get_biterrors(compare_seq, matchseq);

		if (biterrs < biterr_threshold)  return true;

		return false;
	}

	for (int bit = next_bit; bit < prbsN; bit++) {
		testseed.flip(bit);

		if (test_flips(prbsN,testseed,flips_left - 1,bit + 1,subtype,matchseq,biterr_threshold,compare_seq))
			return true;

		testseed.flip(bit);
	}

	return false;
}

std::bitset<512> find_seed(uint16_t prbsN,const std::bitset<512> &startseed,uint8_t subtype,const std::vector<uint64_t> &matchseq, double threshold, uint8_t maxerrs) {
	std::vector<uint64_t> compare_seq(matchseq.size());
	uint64_t biterr_threshold = uint64_t(threshold * double(matchseq.size()) * 64.0);
	for(uint8_t i=0; i<=std::min(int(maxerrs),std::min(prbsN-1,8)); i++) {

		std::bitset<512> testseed = startseed;

		if (test_flips(prbsN,testseed,i,0,subtype,matchseq, biterr_threshold,compare_seq)) {
			return testseed;
		}
	}

	return std::bitset<512>{0};
}

std::pair<std::bitset<512>,std::pair<uint16_t,uint8_t>> find_prbs(std::vector<std::pair<uint16_t,uint8_t>> prbstypes,const std::bitset<512> &startseed,const std::vector<uint64_t> &matchseq, double threshold, uint8_t maxerrs) {

	uint64_t biterr_threshold = uint64_t(threshold * double(matchseq.size()) * 64.0);
	std::vector<uint64_t> compare_seq(matchseq.size());

	uint16_t shortest_prbs = UINT16_MAX;
	for(size_t i = 0; i < prbstypes.size(); i++) {
		if(prbstypes[i].first < shortest_prbs) 
			shortest_prbs = prbstypes[i].first;
	}

	for(uint8_t i=0; i<=std::min(int(maxerrs),std::min(int(shortest_prbs)-1,8)); i++) {

		for(size_t j = 0; j < prbstypes.size(); j++) {
			std::pair<uint16_t,uint8_t> prbstype = prbstypes[j];
			std::bitset<512> testseed = startseed;

			if (test_flips(prbstype.first,testseed,i,0,prbstype.second,matchseq,biterr_threshold,compare_seq))
				return {testseed,prbstype};
		}

	}

	return {std::bitset<512>{0},{0,0}};
}

std::vector<int16_t> get_polynomial_powers(uint16_t prbsN, uint8_t subtype) {
	if (prbsN < PRBS_subtype1_coeffs.size()) {
		if (subtype == 1 && PRBS_subtype1_coeffs[prbsN] != -1) {
			return {int16_t(prbsN),
				PRBS_subtype1_coeffs[prbsN],
				0};
		} else if (subtype == 2 && PRBS_subtype2_coeffs[prbsN][0] != -1) {
			return {int16_t(prbsN),
				PRBS_subtype2_coeffs[prbsN][2],
				PRBS_subtype2_coeffs[prbsN][1],
				PRBS_subtype2_coeffs[prbsN][0],
				0};
		} else if (subtype == 3 && PRBS_subtype3_coeffs[prbsN][0] != -1) {
			return {int16_t(prbsN),
				PRBS_subtype3_coeffs[prbsN][4],
				PRBS_subtype3_coeffs[prbsN][3],
				PRBS_subtype3_coeffs[prbsN][2],
				PRBS_subtype3_coeffs[prbsN][1],
				PRBS_subtype3_coeffs[prbsN][0],
				0};
		}
	}
	return {};
}
