#ifndef QUADRIPARTION_SUPPORT_SPR44_HPP
#define QUADRIPARTION_SUPPORT_SPR44_HPP

#include "stepwise_colorable.hpp"
#include "spr44.hpp"
#include "branch_annotation.hpp"
#include "common.hpp"

namespace quadripartition_support_spr44 {

	using std::array;
	using std::vector;
	using std::string;
	using std::pair;
	using std::size_t;
	using std::unordered_map;
	using std::tuple;
	using std::make_tuple;
	using std::shared_ptr;

	ChangeLog logQuadripartitionSupportSPR("logQuadripartitionSupportSPR",
		"2026-10-16", "Yujie Wang", "add quardripartition support for spr", "minor",
		"2026-10-19", "Chao Zhang", "memory efficiency improvements by DeepSeek", "patch");

	// 与 quadripartition_support 一致的接口拆分：
	//   QUADRIPARTITION_SUPPORT_SPR44                    只描述元数据（SHORT_NAME / FULL_NAME / MAIN_KEY / KEYS），与 Color 无关
	//   QUADRIPARTITION_SUPPORT_SPR44_STEPWISE_COLORABLE 描述 Data<Color> 上的 ZERO / staticInitialize / map / reduce / annotate
	template<typename Support> concept QUADRIPARTITION_SUPPORT_SPR44 = requires{
		{ Support::SHORT_NAME } noexcept -> std::convertible_to<string>;
		{ Support::FULL_NAME } noexcept -> std::convertible_to<string>;
		{ Support::MAIN_KEY } noexcept -> std::convertible_to<string>;
		{ Support::KEYS } noexcept -> std::convertible_to<vector<string> const>;
	};

	template<typename Support, typename Color> concept QUADRIPARTITION_SUPPORT_SPR44_STEPWISE_COLORABLE = requires(Color & color, typename Support::template Data<Color> const& support, common::AnnotatedBinaryTree::Node * node, size_t index, common::Random<std::mt19937_64>&random)
	{
		requires QUADRIPARTITION_SUPPORT_SPR44<Support>;
		requires stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE<Color>;
	{ Support::template Data<Color>::ZERO } noexcept -> std::convertible_to<typename Support::template Data<Color> >;
	{ Support::template Data<Color>::staticInitialize(random, index) } noexcept;
	{ Support::template Data<Color>::map(color, index) } noexcept -> std::convertible_to<array<typename Support::template Data<Color>, 3> >;
	{ Support::template Data<Color>::reduce(support, support) } noexcept -> std::convertible_to<typename Support::template Data<Color> >;
	{ Support::template Data<Color>::annotate(node, support, support, support) } noexcept;
	};

	ChangeLog logSPR44BlockBootstrap("SPR44BlockBootstrap",
		"2026-10-16", "Yujie Wang", "First version", "minor",
		"2026-10-19", "Chao Zhang", "memory efficiency improvements by DeepSeek", "patch",
		"2026-12-29", "Chao Zhang", "Zero-allocation flat block bootstrap data", "patch");

	class SPR44BlockBootstrap {
	public:
		static inline string const SHORT_NAME = "sbb";
		static inline string const FULL_NAME = "SPR44 Block Bootstrap";
		static inline string const MAIN_KEY = "SPR44BlockBootstrap";
		static inline vector<string> const KEYS = { "SPR44BlockBootstrap" };

		template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE C> class Data {
		public:
			using Color = C;
			using score_t = typename Color::score_t;
			using Tree = common::AnnotatedBinaryTree;
			static Data const ZERO;

			static inline size_t constexpr N_BLOCKS = 50;
			static inline size_t constexpr N_BOOTSTRAPS = 1000;
			static size_t nElements;
			static vector<vector<size_t> > bootstrapSPR44;

		private:
			bool isSingle = false;
			size_t singleBlock = 0;
			score_t singleScore = Color::ZERO;
			array<score_t, N_BLOCKS> blockScores{};

			struct BlockTag {};
			Data(BlockTag, size_t iBlock, score_t score) noexcept : isSingle(true), singleBlock(iBlock), singleScore(score) {}

		public:
			template<typename T> static void staticInitialize(common::Random<T>& random, size_t nElmnts) noexcept {
				nElements = nElmnts;
				bootstrapSPR44.clear();
				std::uniform_int_distribution<size_t> uniform(0, N_BLOCKS - 1);
				for (size_t iBootstrap : std::views::iota((size_t)0, N_BOOTSTRAPS)) {
					bootstrapSPR44.emplace_back();
					for (size_t iBlock : std::views::iota((size_t)0, N_BLOCKS)) {
						bootstrapSPR44.back().emplace_back(uniform(random.generator));
					}
				}
				// 供 spr44 侧按块展开使用：常驻内存只与 N_BLOCKS 有关
				spr44_algorithm::bootstrapNBlocks = N_BLOCKS;
				spr44_algorithm::bootstrapBlockIndex.assign(bootstrapSPR44.begin(), bootstrapSPR44.begin() + std::min(bootstrapSPR44.size(), N_BOOTSTRAPS));
			}

			Data() noexcept = default;

			Data(size_t iElement, score_t score) noexcept
				: isSingle(true), singleBlock((nElements > 0) ? (iElement * N_BLOCKS / nElements) : 0), singleScore(score) {}

			static array<Data, 3> map(Color& color, size_t iElement) noexcept {
				array<score_t, 3> scores = color.elementQuadripartitionScores(iElement);
				Data s0(iElement, scores[0]), s1(iElement, scores[1]), s2(iElement, scores[2]);
				return { s0, s1, s2 };
			}

			static Data reduce(Data const& a, Data const& b) noexcept {
				if (!a.isSingle && b.isSingle) {
					Data res = a;
					res.blockScores[b.singleBlock] += b.singleScore;
					return res;
				}
				if (a.isSingle && b.isSingle && a.singleBlock == b.singleBlock) {
					return Data(BlockTag{}, a.singleBlock, a.singleScore + b.singleScore);
				}
				Data res;
				if (a.isSingle) res.blockScores[a.singleBlock] += a.singleScore;
				else {
					for (size_t iBlock : std::views::iota((size_t)0, N_BLOCKS)) res.blockScores[iBlock] += a.blockScores[iBlock];
				}
				if (b.isSingle) res.blockScores[b.singleBlock] += b.singleScore;
				else {
					for (size_t iBlock : std::views::iota((size_t)0, N_BLOCKS)) res.blockScores[iBlock] += b.blockScores[iBlock];
				}
				return res;
			}

			static score_t blockValue(Data const& x, size_t iBlock) noexcept {
				if (x.isSingle) return (x.singleBlock == iBlock) ? x.singleScore : score_t(0);
				return x.blockScores[iBlock];
			}

			static void annotate(common::AnnotatedBinaryTree::Node* node, Data const& left, Data const& right, Data const& outgroup) noexcept {
				auto& values = spr44_algorithm::bootstrapValues<typename Color::score_t>(node);
				if (values.size() != N_BLOCKS) {
					values.assign(N_BLOCKS, std::array<typename Color::score_t, 3>{ 0, 0, 0 });
				}
				// 只存"每块"的三元组：N_BLOCKS 份而不是 N_BOOTSTRAPS 份。
				// replicate 的组合方式由 spr44 侧用 bootstrapBlockIndex 现算。
				for (size_t iBlock : std::views::iota((size_t)0, N_BLOCKS)) {
					values[iBlock] = { blockValue(left, iBlock), blockValue(right, iBlock), blockValue(outgroup, iBlock) };
				}
			}
		};
	};
	template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE Color> SPR44BlockBootstrap::Data<Color> const SPR44BlockBootstrap::Data<Color>::ZERO = SPR44BlockBootstrap::Data<Color>();
	template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE Color> vector<vector<size_t> > SPR44BlockBootstrap::Data<Color>::bootstrapSPR44 = vector<vector<size_t> >();
	template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE Color> size_t SPR44BlockBootstrap::Data<Color>::nElements = 0;

	template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE C> struct ProcedureAttributesSPR44 {
		using Color = C;
		using score_t = Color::score_t;
		template<typename T> using Scheduler = thread_pool::SimpleScheduler<T>;
		template<QUADRIPARTITION_SUPPORT_SPR44 Support> using QuadripartitionScore = spr44_algorithm::StepwiseColorQuadripartitionScore_SPR44<spr44_algorithm::StepwiseColorQuadripartitionScoreDefaultAttributes_SPR44<Color, typename Support::template Data<Color> > >;
		using Random = common::Random<std::mt19937_64>;
	};

	template<typename Attributes> class ProcedureSPR44 : common::LogInfo {
	public:
		using Log = LogInfo;
		using score_t = Attributes::score_t;
		using Tree = common::AnnotatedBinaryTree;
		using Random = Attributes::Random;
		using Color = Attributes::Color;
		using Data = Color::SharedConstData;
		template<typename T> using Scheduler = thread_pool::SimpleScheduler<T>;
		template<typename T> using ThreadPool3 = thread_pool::ThreadPool<std::array<T, 3>, Scheduler>;
		template<QUADRIPARTITION_SUPPORT_SPR44 Support> using QuadripartitionScore = typename Attributes::QuadripartitionScore<Support>;

		template<QUADRIPARTITION_SUPPORT_SPR44 Support, typename Color> requires QUADRIPARTITION_SUPPORT_SPR44_STEPWISE_COLORABLE<Support, Color> static void annotate(Color& color, Data const& data, Tree& tree, size_t nThreads, int verbose) {
			Log log(verbose);
			log.log() << "Annotating " << Support::FULL_NAME << " ..." << std::endl;

			Random random;
			Support::template Data<Color>::staticInitialize(random, data.nElements());
			ThreadPool3<typename Support::template Data<Color> > threadpool(nThreads, 0, data.nElements());
			QuadripartitionScore<Support> qs(color, threadpool, tree, verbose);
			qs.labelTree(Support::template Data<Color>::N_BOOTSTRAPS);
		}
	};

	template<QUADRIPARTITION_SUPPORT_SPR44 S> class BranchAnnotationSPR44 {
	public:
		static std::string const shortName() {
			return S::SHORT_NAME;
		}

		static std::string const fullName() {
			return S::FULL_NAME;
		}

		template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE Color> requires QUADRIPARTITION_SUPPORT_SPR44_STEPWISE_COLORABLE<S, Color> static std::string const annotate(Color::SharedConstData const& data, common::AnnotatedBinaryTree& tree, size_t nThreads, int verbose) {
			Color color(data);
			ProcedureSPR44<ProcedureAttributesSPR44<Color> >::template annotate<S, Color>(color, data, tree, nThreads, verbose);
			return S::MAIN_KEY;
		}

		template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE Color> requires QUADRIPARTITION_SUPPORT_SPR44_STEPWISE_COLORABLE<S, Color> static std::vector<std::string> annotateAll(Color::SharedConstData const& data, common::AnnotatedBinaryTree& tree, size_t nThreads, int verbose) {
			Color color(data);
			ProcedureSPR44<ProcedureAttributesSPR44<Color> >::template annotate<S, Color>(color, data, tree, nThreads, verbose);
			return S::KEYS;
		}
	};

	using BA_SBB = BranchAnnotationSPR44<SPR44BlockBootstrap>;

};

#endif
