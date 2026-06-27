
#pragma ONCE
#include <bitset>
#include <utility>
#include <cstdint>
#include <vector>

std::vector<uint64_t> prbsgen_wrapped(
		uint16_t prbsN,
		uint64_t length,
		std::bitset<512> seed,
		uint64_t offset,
		uint8_t subtype);

uint64_t get_biterrors(
		const std::vector<uint64_t> &a,
		const std::vector<uint64_t> &b);

std::bitset<512> find_seed(
		uint16_t prbsN,
		const std::bitset<512> &startseed,
		uint8_t subtype,
		const std::vector<uint64_t> &matchseq, 
		double threshold, 
		uint8_t maxerrs);

std::vector<int16_t> get_polynomial_powers(
		uint16_t prbsN, 
		uint8_t subtype);

std::pair<std::bitset<512>,std::pair<uint16_t,uint8_t>> find_prbs(
		std::vector<std::pair<uint16_t,uint8_t>> prbstypes,
		const std::bitset<512> &startseed,
		const std::vector<uint64_t> &matchseq, 
		double threshold, 
		uint8_t maxerrs);
