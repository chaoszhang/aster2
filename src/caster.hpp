#ifndef CASTER_HPP
#define CASTER_HPP

#include "stepwise_colorable.hpp"
#include "quadripartition_support.hpp"
#include "quadripartition_support_spr44.hpp"
#include "alignment_utilities.hpp"

namespace caster{

using std::size_t;
using std::views::iota;
using std::vector;
using std::array;
using std::string;
	
namespace DriverHelper {
	template<typename DataClasses> DataClasses read();
};

template<class Attributes> concept STEPWISE_COLOR_ATTRIBUTES = requires
{
    requires std::integral<typename Attributes::score_t> || std::floating_point<typename Attributes::score_t>;
	requires std::integral<typename Attributes::cnt_t> || std::floating_point<typename Attributes::cnt_t>;
	requires std::integral<typename Attributes::cnt4_t> || std::floating_point<typename Attributes::cnt4_t>;
	requires std::integral<typename Attributes::index_t>;
	{ Attributes::ZERO } -> std::convertible_to<typename Attributes::score_t>;
	{ Attributes::EPSILON } -> std::convertible_to<typename Attributes::score_t>;
};

template<typename cnt_taxon_type = unsigned char, typename cnt_type = unsigned short> struct StepwiseColorDefaultAttributes {
	using score_t = double;
	using cnt_taxon_t = cnt_taxon_type;
	using cnt_t = cnt_type;
	using cnt4_t = std::conditional_t<std::same_as<cnt_type, unsigned char>, unsigned int, unsigned long long>;
	using index_t = long long;
	static inline score_t constexpr ZERO = 0;
	static inline score_t constexpr EPSILON = 1e-3;
};

ChangeLog logColor("Color",
	"2026-02-02", "Chao Zhang", "Supporting quadripartiton", "minor",
	"2026-12-29", "Chao Zhang", "Hoist F84 weights and select counter type from a single alignment scan", "patch",
	"2026-12-29", "Chao Zhang", "Pack bool taxon counts 4 bits per array in VecArr4", "patch",
	"2026-12-30", "Chao Zhang", "Add nibbleAt fast path for bool taxon counts", "patch",
	"2026-12-30", "Chao Zhang", "Use auto-selected counter type in caster-dist", "patch");
namespace detail {

template<typename T>
class VecArr4 : public vector<array<T, 4> > {
public:
	using vector<array<T, 4> >::vector;
};

template<>
class VecArr4<bool> {
	vector<char> bytes; // 2 entries per byte, 4 bits each: entry 2k -> low nibble, entry 2k+1 -> high nibble
	size_t nEntries = 0;

	static unsigned char nibble(char byte, unsigned shift) noexcept {
		return (static_cast<unsigned char>(byte) >> shift) & 0x0Fu;
	}
	static void setNibble(char& byte, unsigned shift, unsigned char value) noexcept {
		byte = static_cast<char>((static_cast<unsigned char>(byte) & ~(0x0Fu << shift)) | ((value & 0x0Fu) << shift));
	}
public:
	struct Arr4 {
		char& bits;
		unsigned shift;
		struct BitRef {
			char& bits;
			unsigned offset;
			operator bool() const noexcept { return (static_cast<unsigned char>(bits) >> offset) & 1u; }
			BitRef& operator=(bool value) noexcept {
				unsigned char b = static_cast<unsigned char>(bits);
				bits = static_cast<char>(value ? (b | (1u << offset)) : (b & ~(1u << offset)));
				return *this;
			}
			BitRef& operator+=(int value) noexcept {
				if (value > 0) *this = true;
				else if (value < 0) *this = false;
				return *this;
			}
		};
		Arr4(char& b, unsigned s) noexcept : bits(b), shift(s) {}
		BitRef operator[](size_t i) noexcept { return BitRef{bits, shift + static_cast<unsigned>(i)}; }
	};
	struct ConstArr4 {
		char const& bits;
		unsigned shift;
		ConstArr4(char const& b, unsigned s) noexcept : bits(b), shift(s) {}
		bool operator[](size_t i) const noexcept { return (static_cast<unsigned char>(bits) >> (shift + static_cast<unsigned>(i))) & 1u; }
	};

	VecArr4() = default;
	explicit VecArr4(size_t n) : bytes((n + 1) / 2, 0), nEntries(n) {}
	VecArr4(VecArr4 const&) = default;
	VecArr4(VecArr4&&) noexcept = default;
	VecArr4& operator=(VecArr4 const&) = default;
	VecArr4& operator=(VecArr4&&) noexcept = default;

	size_t size() const noexcept { return nEntries; }
	bool empty() const noexcept { return nEntries == 0; }

	void resize(size_t n) {
		size_t const newBytes = (n + 1) / 2;
		bytes.resize(newBytes, 0);
		if ((n & 1u) && !bytes.empty()) bytes.back() = static_cast<char>(static_cast<unsigned char>(bytes.back()) & 0x0Fu);
		nEntries = n;
	}
	void resize(size_t n, VecArr4 const& value) {
		size_t const old = nEntries;
		resize(n);
		for (size_t i = old; i < n; i++)
			setNibble(bytes[i >> 1], (i & 1u) ? 4u : 0u,
				i < value.nEntries ? nibble(value.bytes[i >> 1], (i & 1u) ? 4u : 0u) : 0);
	}

	Arr4 operator[](size_t i) noexcept { return Arr4(bytes[i >> 1], (i & 1u) ? 4u : 0u); }
	ConstArr4 operator[](size_t i) const noexcept { return ConstArr4(bytes[i >> 1], (i & 1u) ? 4u : 0u); }
	unsigned char nibbleAt(size_t i) const noexcept { return nibble(bytes[i >> 1], (i & 1u) ? 4u : 0u); }
};

} // namespace detail


template<STEPWISE_COLOR_ATTRIBUTES Attributes> class Color{
public:
	using cnt_taxon_t = Attributes::cnt_taxon_t;
	using cnt_t = Attributes::cnt_t;
	using cnt4_t = Attributes::cnt4_t;
	using index_t = Attributes::index_t;
	using score_t = Attributes::score_t;
	static inline bool constexpr IS_ROOTED = false;
	static inline score_t constexpr ZERO = Attributes::ZERO;
	static inline score_t constexpr EPSILON = Attributes::EPSILON;
	
	struct SharedConstData{
		using ParentClass = Color<Attributes>;

		struct Element{
			index_t iGenomePosBegin = 0;
			index_t nPos = 0;
			vector<detail::VecArr4<cnt_taxon_t> > cnts; // cnts[iRow][iPos][iNucleotide] -> count
			vector<index_t> taxon2row; // taxon2row[iTaxon] -> iRow in cnts
			array<score_t, 4> eqFreqs{}; // eqFreqs[iNucleotide]

			bool hasTaxon(size_t iTaxon) const noexcept{
				return iTaxon < taxon2row.size() && taxon2row[iTaxon] != -1;
			}
		};

		vector<Element> elements;
		index_t nGenomePos = 0;

		size_t nElements() const noexcept { return elements.size(); }
    };

private:
	SharedConstData const& sharedConstData;
    vector<array<array<cnt_t, 4>, 4> > colorCnts; // colorCnts[iGenomePos][iColor][iNucleotide] -> count

	template<bool isSet> inline void elementSetOrClearTaxonColor(size_t iElement, size_t iTaxon, size_t iColor) noexcept{
		typename SharedConstData::Element const& element = sharedConstData.elements[iElement];
		if (!element.hasTaxon(iTaxon)) return;
		index_t const iRow = element.taxon2row[iTaxon];
		index_t const iPosBegin = element.iGenomePosBegin;
		if constexpr (std::same_as<cnt_taxon_t, bool>) {
			auto const& row = element.cnts[iRow];
			for (index_t iPos : iota((index_t)0, element.nPos)) {
				unsigned char const nib = row.nibbleAt(iPos);
				if (!nib) continue;
				auto& colorArr = colorCnts[iPosBegin + iPos][iColor];
				if ((nib & (nib - 1u)) == 0u) {
					size_t const nuc = (nib == 1u) ? 0u : (nib == 2u) ? 1u : (nib == 4u) ? 2u : 3u;
					if constexpr (isSet) colorArr[nuc] += 1;
					else colorArr[nuc] -= 1;
				}
				else {
					for (unsigned nuc = 0; nuc < 4u; ++nuc) {
						if (nib & (1u << nuc)) {
							if constexpr (isSet) colorArr[nuc] += 1;
							else colorArr[nuc] -= 1;
						}
					}
				}
			}
		}
		else {
			for (index_t iPos : iota((index_t)0, element.nPos)){
				for (index_t iNucleotide : iota((index_t)0, (index_t)4)) {
					cnt_t& colorCnt = colorCnts[iPosBegin + iPos][iColor][iNucleotide];
					cnt_t cnt = element.cnts[iRow][iPos][iNucleotide];
					if constexpr (isSet) colorCnt += cnt;
					else colorCnt -= cnt;
				}
			}
		}
	}
	
	inline static cnt4_t XXYY(cnt4_t x0, cnt4_t x1, cnt4_t x2, cnt4_t y0, cnt4_t y1, cnt4_t y2) noexcept{
		return x0 * (x0 - 1) * y1 * y2 + x1 * (x1 - 1) * y2 * y0 + x2 * (x2 - 1) * y0 * y1
			 + y0 * (y0 - 1) * x1 * x2 + y1 * (y1 - 1) * x2 * x0 + y2 * (y2 - 1) * x0 * x1;
	}

	struct F84Weights {
		score_t w_rryy, w_ry2, w_r2y, w_r2y2;

		explicit F84Weights(array<score_t, 4> const& pi) noexcept {
			score_t const A = pi[0], C = pi[1], G = pi[2], T = pi[3];
			score_t const R = A + G, Y = C + T, R2 = A * A + G * G, Y2 = C * C + T * T;
			score_t const RR = R * R, YY = Y * Y;
			w_rryy = R2 * Y2;
			w_ry2 = RR * Y2;
			w_r2y = R2 * YY;
			w_r2y2 = RR * YY;
		}
	};

	inline static score_t scorePos(array<array<cnt_t, 4>, 4> const &cnt, F84Weights const &w) noexcept{
		cnt4_t const a0 = cnt[0][0], c0 = cnt[0][1], g0 = cnt[0][2], t0 = cnt[0][3], r0 = a0 + g0, y0 = c0 + t0;
		cnt4_t const a1 = cnt[1][0], c1 = cnt[1][1], g1 = cnt[1][2], t1 = cnt[1][3], r1 = a1 + g1, y1 = c1 + t1;
		cnt4_t const a2 = cnt[2][0], c2 = cnt[2][1], g2 = cnt[2][2], t2 = cnt[2][3], r2 = a2 + g2, y2 = c2 + t2;
		
		cnt4_t const rryy = XXYY(r0, r1, r2, y0, y1, y2);

		cnt4_t const aayy = XXYY(a0, a1, a2, y0, y1, y2);
		cnt4_t const ggyy = XXYY(g0, g1, g2, y0, y1, y2);
		cnt4_t const rrcc = XXYY(r0, r1, r2, c0, c1, c2);
		cnt4_t const rrtt = XXYY(r0, r1, r2, t0, t1, t2);
		
		cnt4_t const aacc = XXYY(a0, a1, a2, c0, c1, c2);
		cnt4_t const aatt = XXYY(a0, a1, a2, t0, t1, t2);
		cnt4_t const ggcc = XXYY(g0, g1, g2, c0, c1, c2);
		cnt4_t const ggtt = XXYY(g0, g1, g2, t0, t1, t2);
		
		return rryy * w.w_rryy - (aayy + ggyy) * w.w_ry2 - (rrcc + rrtt) * w.w_r2y
			 + (aacc + aatt + ggcc + ggtt) * w.w_r2y2;
	}
	
	inline static cnt4_t quadXXYY(cnt4_t x0, cnt4_t x1, cnt4_t x2, cnt4_t x3, cnt4_t y0, cnt4_t y1, cnt4_t y2, cnt4_t y3) noexcept {
		return x0 * x1 * y2 * y3 + y0 * y1 * x2 * x3;
	}

	inline static score_t quadPos(array<cnt_t, 4> const& cnt0, array<cnt_t, 4> const& cnt1,
		array<cnt_t, 4> const& cnt2, array<cnt_t, 4> const& cnt3, F84Weights const& w) noexcept {
		cnt4_t const a0 = cnt0[0], c0 = cnt0[1], g0 = cnt0[2], t0 = cnt0[3], r0 = a0 + g0, y0 = c0 + t0;
		cnt4_t const a1 = cnt1[0], c1 = cnt1[1], g1 = cnt1[2], t1 = cnt1[3], r1 = a1 + g1, y1 = c1 + t1;
		cnt4_t const a2 = cnt2[0], c2 = cnt2[1], g2 = cnt2[2], t2 = cnt2[3], r2 = a2 + g2, y2 = c2 + t2;
		cnt4_t const a3 = cnt3[0], c3 = cnt3[1], g3 = cnt3[2], t3 = cnt3[3], r3 = a3 + g3, y3 = c3 + t3;

		cnt4_t const rryy = quadXXYY(r0, r1, r2, r3, y0, y1, y2, y3);

		cnt4_t const aayy = quadXXYY(a0, a1, a2, a3, y0, y1, y2, y3);
		cnt4_t const ggyy = quadXXYY(g0, g1, g2, g3, y0, y1, y2, y3);
		cnt4_t const rrcc = quadXXYY(r0, r1, r2, r3, c0, c1, c2, c3);
		cnt4_t const rrtt = quadXXYY(r0, r1, r2, r3, t0, t1, t2, t3);

		cnt4_t const aacc = quadXXYY(a0, a1, a2, a3, c0, c1, c2, c3);
		cnt4_t const aatt = quadXXYY(a0, a1, a2, a3, t0, t1, t2, t3);
		cnt4_t const ggcc = quadXXYY(g0, g1, g2, g3, c0, c1, c2, c3);
		cnt4_t const ggtt = quadXXYY(g0, g1, g2, g3, t0, t1, t2, t3);

		return rryy * w.w_rryy - (aayy + ggyy) * w.w_ry2 - (rrcc + rrtt) * w.w_r2y
			+ (aacc + aatt + ggcc + ggtt) * w.w_r2y2;
	}

	inline static array<score_t, 3> quadPos(array<array<cnt_t, 4>, 4> const& cnt, F84Weights const& w) noexcept {
		return { quadPos(cnt[0], cnt[1], cnt[2], cnt[3], w),
				quadPos(cnt[0], cnt[2], cnt[1], cnt[3], w),
				quadPos(cnt[0], cnt[3], cnt[1], cnt[2], w) };
	}

public:
	void elementSetTaxonColor(size_t iElement, size_t iTaxon, size_t iColor) noexcept{
		elementSetOrClearTaxonColor<true>(iElement, iTaxon, iColor);
	}
	
	void elementClearTaxonColor(size_t iElement, size_t iTaxon, size_t iColor) noexcept{
		elementSetOrClearTaxonColor<false>(iElement, iTaxon, iColor);
	}
	
	score_t elementScore(size_t iElement) const noexcept{
		typename SharedConstData::Element const& element = sharedConstData.elements[iElement];
		index_t const iGenomePosBegin = element.iGenomePosBegin;
		index_t const nPos = element.nPos;
		F84Weights const weights(element.eqFreqs);

		score_t res = 0;
		for (index_t iPos : iota((index_t)0, nPos)){
			res += scorePos(colorCnts[iGenomePosBegin + iPos], weights);
		}
		return res;
	}

	array<score_t, 3> elementQuadripartitionScores(size_t iElement) const noexcept {
		typename SharedConstData::Element const& element = sharedConstData.elements[iElement];
		index_t const iGenomePosBegin = element.iGenomePosBegin;
		index_t const nPos = element.nPos;
		F84Weights const weights(element.eqFreqs);

		array<score_t, 3> res = {0, 0, 0};
		for (index_t iPos : iota((index_t)0, nPos)) {
			array<score_t, 3> part = quadPos(colorCnts[iGenomePosBegin + iPos], weights);
			for (index_t i : iota((index_t)0, (index_t)3)) res[i] += part[i];
		}
		return res;
	}

	Color(SharedConstData const& data) noexcept : sharedConstData(data), colorCnts(data.nGenomePos) {}

	template<typename DataClasses> friend DataClasses DriverHelper::read();
};

ChangeLog logDriverHelper("DriverHelper",
	"2026-02-04", "Chao Zhang", "Little code refactoring, no functional change", "patch");

namespace DriverHelper {

using namespace std;

template<typename T, typename T2> array<T, 4>& operator+=(array<T, 4>& a, const array<T2, 4>& b) {
	for (int j = 0; j < 4; j++) {
		a[j] += b[j];
	}
	return a;
}

template<typename T> T sum(const array<T, 4>& cnt) {
	T result = 0;
	for (int j = 0; j < 4; j++) {
		result += cnt[j];
	}
	return result;
}

struct AlignmentBlockMeta {
	size_t nChunk = 0;
	vector<vector<size_t> > sites;
	vector<array<double, 4> > eqfreq;
	unordered_map<size_t, size_t> taxon2row;
};

struct AlignmentScanSummary {
	vector<AlignmentBlockMeta> alignments;
	size_t globalMaxSpeciesman = 0;
	size_t globalMaxTotalSpeciesmen = 0;
};

inline AlignmentScanSummary scanAlignments(string const& file) {
	AlignmentScanSummary summary;
	alignment_utilities::AlignmentParser AP(file, 2);
	size_t const chunkMaxSize = ARG.get<size_t>("chunk");
	while (AP.nextAlignment()) {
		size_t const nSites = AP.getLength();
		AlignmentBlockMeta meta;
		meta.nChunk = (nSites + chunkMaxSize - 1) / chunkMaxSize;
		meta.sites.resize(meta.nChunk);

		size_t nTotalSpeciesmen = 0;
		unordered_map<size_t, size_t> nSpeciesmen;
		vector<array<unsigned short, 4> > freq(nSites);
		while (AP.nextSeq()) {
			size_t const iTaxon = common::taxonName2ID[AP.getName()];
			nTotalSpeciesmen++;
			nSpeciesmen[iTaxon]++;
			if (!meta.taxon2row.count(iTaxon)) meta.taxon2row[iTaxon] = meta.taxon2row.size();
			string seq = AP.getSeq();
			for (size_t i = 0; i < seq.size(); i++) {
				switch (seq[i]) {
					case 'A': freq[i][0]++; break;
					case 'C': freq[i][1]++; break;
					case 'G': freq[i][2]++; break;
					case 'T': freq[i][3]++; break;
				}
			}
		}

		size_t maxSpeciesman = 0;
		for (auto const& kv : nSpeciesmen) maxSpeciesman = std::max(maxSpeciesman, kv.second);
		summary.globalMaxSpeciesman = std::max(summary.globalMaxSpeciesman, maxSpeciesman);
		summary.globalMaxTotalSpeciesmen = std::max(summary.globalMaxTotalSpeciesmen, nTotalSpeciesmen);

		for (size_t i = 0; i < meta.nChunk; i++) {
			size_t const s = i * nSites / meta.nChunk, t = (i + 1) * nSites / meta.nChunk;
			array<size_t, 4> sumFreq = {};
			for (size_t j = s; j < t; j++) {
				sumFreq += freq[j];
			#ifdef CUSTOMIZED_ANNOTATION_TERMINAL_LENGTH
				meta.sites[i].push_back(j);
			#else
				if (freq[j][0] + freq[j][2] >= 2 && freq[j][1] + freq[j][3] >= 2) meta.sites[i].push_back(j);
			#endif
			}
			double const total = sum(sumFreq);
			if (total > 0) meta.eqfreq.push_back({ sumFreq[0] / total, sumFreq[1] / total, sumFreq[2] / total, sumFreq[3] / total });
			else meta.eqfreq.push_back({ 0.25, 0.25, 0.25, 0.25 });
		}
		summary.alignments.push_back(std::move(meta));
	}
	return summary;
}

template<typename DataClass> DataClass populateFromScan(string const& file, AlignmentScanSummary const& summary) {
	DataClass sharedConstData;
	alignment_utilities::AlignmentParser AP2(file, 3);
	for (AlignmentBlockMeta const& meta : summary.alignments) {
		AP2.nextAlignment();
		size_t const iElementBegin = sharedConstData.elements.size();
		for (size_t i = 0; i < meta.nChunk; i++) {
			typename DataClass::Element element;
			element.iGenomePosBegin = sharedConstData.nGenomePos;
			element.nPos = meta.sites[i].size();
			element.cnts.resize(meta.taxon2row.size(), detail::VecArr4<typename DataClass::ParentClass::cnt_taxon_t>(element.nPos));
			element.taxon2row.resize(common::taxonName2ID.nTaxa(), -1);
			element.eqFreqs = meta.eqfreq[i];
			sharedConstData.elements.push_back(std::move(element));
			sharedConstData.nGenomePos += meta.sites[i].size();
		}
		while (AP2.nextSeq()) {
			size_t const iTaxon = common::taxonName2ID[AP2.getName()];
			size_t const iRow = meta.taxon2row.at(iTaxon);
			string seq = AP2.getSeq();
			for (size_t iChunk : iota((size_t)0, meta.nChunk)) {
				typename DataClass::Element& element = sharedConstData.elements[iElementBegin + iChunk];
				element.taxon2row[iTaxon] = iRow;
				for (size_t iPos : iota((size_t)0, meta.sites[iChunk].size())) {
					switch (seq[meta.sites[iChunk][iPos]]) {
						case 'A': element.cnts[iRow][iPos][0] += 1; break;
						case 'C': element.cnts[iRow][iPos][1] += 1; break;
						case 'G': element.cnts[iRow][iPos][2] += 1; break;
						case 'T': element.cnts[iRow][iPos][3] += 1; break;
					}
				}
			}
		}
	}
	return sharedConstData;
}

template<typename DataClass> DataClass read() {
	using cnt_taxon_t = typename DataClass::ParentClass::cnt_taxon_t;
	using cnt_t = typename DataClass::ParentClass::cnt_t;

	string const& file = ARG.get<string>("input");
	AlignmentScanSummary summary = scanAlignments(file);
	if (std::same_as<cnt_taxon_t, bool> && summary.globalMaxSpeciesman >= 2)
		throw std::logic_error("Incompatible cnt_taxon_t");
	if (std::same_as<cnt_taxon_t, unsigned char> && summary.globalMaxSpeciesman >= 256)
		throw std::logic_error("Incompatible cnt_taxon_t");
	if (std::same_as<cnt_t, unsigned char> && summary.globalMaxTotalSpeciesmen >= 256)
		throw std::logic_error("Incompatible cnt_t");
	if (summary.globalMaxSpeciesman >= 65536 || summary.globalMaxTotalSpeciesmen >= 65536) {
		common::LogInfo err(-100);
		err.log() << "More than 65535 haploid genomes detected! Unsupported by 16-bit counters." << std::endl;
		exit(-1);
	}
	return populateFromScan<DataClass>(file, summary);
}

template<typename DataClasses> DataClasses readAuto() {
	string const& file = ARG.get<string>("input");
	AlignmentScanSummary summary = scanAlignments(file);
	if (summary.globalMaxSpeciesman >= 65536 || summary.globalMaxTotalSpeciesmen >= 65536) {
		common::LogInfo err(-100);
		err.log() << "More than 65535 haploid genomes detected! Please ask the author for a 32-bit build." << std::endl;
		exit(-1);
	}
	if (summary.globalMaxSpeciesman < 2) {
		if (summary.globalMaxTotalSpeciesmen < 256)
			return populateFromScan<std::variant_alternative_t<0, DataClasses> >(file, summary);
		return populateFromScan<std::variant_alternative_t<2, DataClasses> >(file, summary);
	}
	if (summary.globalMaxTotalSpeciesmen < 256)
		return populateFromScan<std::variant_alternative_t<1, DataClasses> >(file, summary);
	if (summary.globalMaxSpeciesman < 256)
		return populateFromScan<std::variant_alternative_t<3, DataClasses> >(file, summary);
	return populateFromScan<std::variant_alternative_t<4, DataClasses> >(file, summary);
}

};

ChangeLog logDriver("Driver",
	"2026-02-01", "Chao Zhang", "Change programName to caster", "patch",
	"2026-02-08", "Chao Zhang", "Adding more type support", "patch");

template<bool> class Driver : public common::LogInfo
{
	using string = std::string;

public:
	// VecArr4<bool> stores each 4-count array in 4 bits (half a byte), so bool variants use 1/8 the cnts memory of unsigned char.
	using DataClasses = std::variant<
		typename Color<StepwiseColorDefaultAttributes<bool, unsigned char> >::SharedConstData,
		typename Color<StepwiseColorDefaultAttributes<unsigned char, unsigned char> >::SharedConstData,
		typename Color<StepwiseColorDefaultAttributes<bool, unsigned short> >::SharedConstData,
		typename Color<StepwiseColorDefaultAttributes<unsigned char, unsigned short> >::SharedConstData,
		typename Color<StepwiseColorDefaultAttributes<unsigned short, unsigned short> >::SharedConstData>;
	using BranchAnnotations = branch_annotation::BranchAnnotations<quadripartition_support::BA_QS, quadripartition_support::BA_LBB, quadripartition_support_spr44::BA_SBB, quadripartition_support::BA_CU_CASTER>;

	static std::string constexpr DEFAULT_SUPPORT_ANNOTATION() noexcept { return "sbb"; };
	static std::string constexpr DEFAULT_LENGTH_ANNOTATION() noexcept { return "cu"; };
	
	static std::pair<string, string> programNames() noexcept {
		return { "caster", "Coalescence-aware Alignment-based Species Tree EstimatoR" };
	}

	static void addArguments() noexcept {
		ARG.addArgument('\0', "chunk", "integer", "The maximum number of sites in each local aligment block for parameter estimation", 0, true, true, "10000");
	}

	static DataClasses getStepwiseColorSharedConstData() noexcept {
		return DriverHelper::readAuto<DataClasses>();
	}
};

class Documentation : public common::DocumentationBase {
protected:
	string introduction() const noexcept override {
		return R"YOHANETYO(# Coalescence-aware Alignment-based Species Tree EstimatoR (CASTER)

[<img src="../misc/CASTER.png" width="500"/>](../misc/CASTER.png)

Genome-wide data have the promise of dramatically improving phylogenetic inferences. Yet, inferring the true phylogeny remains a challenge, mainly because the evolutionary histories of different genomic regions differ. The traditional concatenation approach ignores such differences, resulting in both theoretical and empirical shortcomings. In response, many discordance-aware inference methods have been developed. Yet, all have their own weaknesses. Many methods rely on short recombination-free genomic segments to build gene trees and thus suffer from a lack of signals for gene tree reconstruction, resulting in poor species tree. Some methods wrongly assume that the rate of evolution is uniform across the species tree. Yet, others lack enough scalability to analyze phylogenomic data.

We introduce a new site-based species tree inference method that seeks to address these challenges without reconstructing gene trees. Our method, called CASTER (Coalescence-aware Alignment-based Species Tree EstimatoR), has two flavors: CASTER-site and CASTER-pair. The first is based on patterns in individual sites and the second is based on pairs of sites.

CASTER has several outstanding features:
1. CASTER introduces two new optimization objectives based on genomic site patterns of four species; we show that optimizing these objectives produces two estimators: CASTER-site is statistically consistent under MSC+F84 model while allowing mutation rate to change across sites and across species tree branches; CASTER-pair is statistically consistent under MSC+LM model under further assumptions.
2. CASTER comes with a scalable algorithm to optimize the objectives summed over all species quartets. Remarkably, its time complexity is linear to the number of sites and at most quasi-quadratic with respect to the number of species.
3. CASTER can handle multiple samples per species, and CASTER-site specifically can work with allele frequencies of unphased multiploid.
4. CASTER is extremenly memory efficent, requiring <1 byte per SNP per sample

Under extensive simulation of genome-wide data, including recombination, we show that both CASTER-site and CASTER-pair out-perform concatenation using RAxML-ng, as well as discordance-aware methods SVDQuartets and wASTRAL in terms of both accuracy and running time. Noticeably, CASTER-site is 60 - 150X faster than the alternative methods. It reconstructs an Avian tree of 51 species from aligned genomes with 254 million SNPs in only 3.5 hours on an 8-core desktop machine with 32 GB memory. It can also reconstruct a species tree of 201 species with approximately 2 billion SNPs using a server of 256 GB memory.

Our results suggest that CASTER-site and CASTER-pair can fulfill the need for large-scale phylogenomic inferences.

## Publication

Chao Zhang, Rasmus Nielsen, Siavash Mirarab, CASTER: Direct species tree inference from whole-genome alignments. Science (2025) https://www.science.org/doi/10.1126/science.adk9688

## Notice

This executable implements **CASTER-site**; CASTER-pair is not included in ASTER2 and remains available in the ASTER package. Since the two flavors assume different models, please run both and choose the result that makes more sense if you can.

## Advanced options

The species tree is found by stepwise addition of taxa followed by an SPR search. The number of placement rounds is controlled by `-r` (initial rounds, 8 by default) and `-s` (subsequent rounds, 8 by default):

```
bin/caster -r 16 -s 16 -i INPUT_FILE -o OUTPUT_FILE
```

Guide trees can be supplied to restrict or speed up the search:

```
bin/caster -g GUIDE_TREES_IN_NEWICK_FORMAT -i INPUT_FILE -o OUTPUT_FILE
```

Internal branches can carry an annotation computed by `-u`, and branch lengths an annotation computed by `-l`:

* `sbb` - SPR block bootstrap (default for `-u`)
* `lbb` - local block bootstrap
* `qs` - quartet score
* `cu` - coalescent unit length (default for `-l`)
* `none`, or `verbose` (for `-u` only) - no annotation, or report every quantity

```
bin/caster -u lbb -l cu -i INPUT_FILE -o OUTPUT_FILE
```

Mutation-rate parameters are estimated from local alignment blocks. `--chunk` sets the maximum number of sites per block (10000 by default); smaller blocks accommodate more heterogeneity at a higher computational cost:

```
bin/caster --chunk 500 -i INPUT_FILE -o OUTPUT_FILE
```

To root the estimated tree at a given outgroup, use `--root`:

```
bin/caster --root YOUR_OUTGROUP -i INPUT_FILE -o OUTPUT_FILE
```
)YOHANETYO";
	}

	string input() const noexcept override {
		return R"YOHANETYO(# STOP!
Please make sure you removed paralogous alignment regions using `RepeatMasker` or alike. This will improve the accuracy of CASTER on biological datasets!

# INPUT
* The input is recommended to be a single Phylip file or vertically concatenated Phylip files in one file.
* The input can also be a single MSA in Fasta format.
* The input can also be a text file containing a list of Fasta files (one file per line).
* The input file(s) can have missing taxa and multiple speciesmen/copies per taxon.

Examples:

Single Phylip file:
```
4 3
taxon_A AAA
taxon_C CCC
taxon_G GGG
taxon_T TTT
```

Multiple Phylip files concatenated, multiploid (if using `CASTER-pair`, genes must be phased; if using `CASTER-site`, you can arbitrarily phase them):
```
6 3
taxon_A AAA
taxon_A AAA
taxon_A AAA
taxon_A AAA
taxon_C CCC
taxon_C CCC
4 2
taxon_A AA
taxon_A AA
taxon_T TT
taxon_T TT
```

Single Fasta file, multiple speciesmen:
```
>taxon_A
AAA
>taxon_A
ACA
>taxon_C
CCC
>taxon_G
GGG
>taxon_T
TTT
```
Mapping file:
```
alias_A1 taxon_A
alias_A2 taxon_A
```

Multiple Fasta file:
```
gene1.fasta
gene2.fasta
```
In `gene1.fasta`:
```
>taxon_A
AAA
>taxon_C
CCC
>taxon_G
GGG
>taxon_T
TTT
```
In `gene2.fasta` (order can change, fasta files can have missing taxa):
```
>taxon_C
CC
>taxon_A
AA
>taxon_T
TT
```

Notice: only `CASTER-site` works on unphased SNPs, you can translate VCF files into Fasta (or Phylip) in the following way.

VCF:
```
taxon_A
A/A/C/T
A/A/G/G
```
Fasta (order and phasing do not matter):
```
>taxon_A
AA
>taxon_A
AA
>taxon_A
CG
>taxon_A
TG
```
)YOHANETYO";
	}

	string programName() const noexcept override { return "caster"; }

	string exampleInput() const noexcept override { return "alignment.phylip"; }
};

};
#endif
