#ifndef SPR44_HPP
#define SPR44_HPP

#include "common.hpp"
#include "stepwise_colorable.hpp"
#include "threadpool.hpp"
#include <iomanip>
#include <sstream>

namespace spr44_algorithm {

	using std::size_t;
	using std::string;
	using std::vector;
	using std::array;
	using std::cerr;
	using std::endl;

	using std::tuple;
	using std::pair;
	using std::make_tuple;
	using std::make_pair;
	using std::get;
	using std::unordered_map;
	using std::map;
	using std::shared_ptr;

	ChangeLog logSPR("logSPR",
		"2026-10-16", "Yujie Wang", "add spr", "minor",
		"2026-10-19", "Chao Zhang", "memory efficiency improvements by DeepSeek", "patch",
		"2026-12-14", "Zuizhi Chen", "support disjoint batch multi-branch SPR moves per pass by Gemini", "minor");

	template<class T> concept QUADRIPARTITION_SCORE_ALGORITHM = requires(T t, typename T::Color & color, typename T::ThreadPool & threadPool, common::AnnotatedBinaryTree & tree, std::size_t index, typename T::score_t score, void annotator(common::AnnotatedBinaryTree::Node*, typename T::score_t, typename T::score_t, typename T::score_t), int verbose) {
		requires std::derived_from<T, common::LogInfo>;
		requires std::same_as<array<typename T::score_t, 3>, typename T::ThreadPool::score_t>;
		requires thread_pool::THREAD_POOL<typename T::ThreadPool>;
	{ T{ color, threadPool, tree, verbose } };
	{ t.labelTree(size_t()) };
	};

	template<class T> concept SPR44_ALGORITHM = requires {
		requires QUADRIPARTITION_SCORE_ALGORITHM<T>;
		requires std::same_as<typename T::score_t, typename T::Color::score_t>;
		requires std::integral<typename T::score_t> || std::floating_point<typename T::score_t>;
	};

	template<class Attributes> concept STEPWISE_COLOR_QUADRIPARTITION_SCORE_ATTRIBUTES = requires(typename Attributes::score_t score) {
		requires stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE<typename Attributes::Color>;
		requires thread_pool::SCHEDULER<Attributes::template Scheduler, typename Attributes::Color::score_t>;
	{ Attributes::ZERO } noexcept -> std::convertible_to<typename Attributes::score_t const>;
	};

	template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE SC, typename Support> struct StepwiseColorQuadripartitionScoreDefaultAttributes_SPR44 {
		using Color = SC;
		using score_t = Support;
		template<typename T> using Scheduler = thread_pool::SimpleScheduler<T>;

		static inline score_t const ZERO = score_t::ZERO;

		static array<score_t, 3> map(Color& color, size_t iElement) { return score_t::map(color, iElement); }

		static score_t reduce(score_t const& a, score_t const& b) { return score_t::reduce(a, b); }

		static void annotate(common::AnnotatedBinaryTree::Node* node, score_t left, score_t right, score_t outgroup) { score_t::annotate(node, left, right, outgroup); }
	};

	template<class Attributes> concept STEPWISE_COLOR_SPR44_ATTRIBUTES = requires{
		requires STEPWISE_COLOR_QUADRIPARTITION_SCORE_ATTRIBUTES<Attributes>;
		requires std::same_as<typename Attributes::score_t, typename Attributes::Color::score_t>;
	};

	template<stepwise_colorable::QUADRIPARTITION_STEPWISE_COLORABLE SC> struct StepwiseColorSPR44DefaultAttributes {
		using Color = SC;
		using score_t = Color::score_t;
		template<typename T> using Scheduler = thread_pool::SimpleScheduler<T>;
		static inline score_t constexpr ZERO = Color::ZERO;

		static array<score_t, 3> map(Color& color, size_t iElement) { return color.elementQuadripartitionScores(iElement); }

		static score_t reduce(score_t const& a, score_t const& b) { return a + b; }

		static void annotate(common::AnnotatedBinaryTree::Node*, score_t, score_t, score_t, string) noexcept {}
	};

	static inline std::string const BOOTSTRAP_VALUES_ATTR = "spr44_bootstrap_values";
	static inline std::string const BOOTSTRAP_SUPPORT_KEY = "SPR44BlockBootstrap";

	template<typename score_t> using BootstrapValues = vector<std::array<score_t, 3> >;

	template<typename score_t>
	BootstrapValues<score_t>& bootstrapValues(common::AnnotatedBinaryTree::Node* node) {
		using BV = BootstrapValues<score_t>;
		if (!node->has<std::shared_ptr<BV> >(BOOTSTRAP_VALUES_ATTR)) {
			node->set(BOOTSTRAP_VALUES_ATTR, std::make_shared<BV>());
		}
		return *node->get<std::shared_ptr<BV> >(BOOTSTRAP_VALUES_ATTR);
	}

	// ---- 内存优化：支持度按"块"存储，而不是按"replicate"存储 ----------------
	// N_BLOCKS(50) 个块的 (s0,s1,s2) 足以表达全部 N_BOOTSTRAPS(1000) 个 replicate
	// （每个 replicate = 50 次有放回抽样），常驻内存因此从 O(N_BOOTSTRAPS * nTaxa)
	// 降到 O(N_BLOCKS * nTaxa)。bootstrapBlockIndex 由 Support::staticInitialize 填充。
	inline std::vector<std::vector<size_t> > bootstrapBlockIndex = {};
	inline size_t bootstrapNBlocks = 0;

	template<STEPWISE_COLOR_QUADRIPARTITION_SCORE_ATTRIBUTES Attributes> class StepwiseColorQuadripartitionScore_SPR44 : public common::LogInfo {
	public:
		using Color = Attributes::Color;
		using score_t = Attributes::score_t;
		using ThreadPool = thread_pool::ThreadPool<array<score_t, 3>, Attributes::template Scheduler>;
		using Tree = common::AnnotatedBinaryTree;
		static inline string const PLACE44 = "PLACE44";
		static inline string const PlaceAns = "PlaceAns";
		static inline string const LEAF_ID = Tree::LEAF_ID;
		static inline score_t const ZERO = Attributes::ZERO;
		static inline bool const IS_ROOTED = Color::IS_ROOTED;

	protected:
		Color& stepwiseColor;
		ThreadPool& threadPool;
		Tree& tree;
		thread_pool::Instruction<array<score_t, 3> > instr;
		std::queue<array<score_t, 3> > results;
		std::unordered_map<Tree::Node*, size_t> leafId;

		size_t nBootstraps = 0;
		size_t wordsPerNode = 0;
		vector<Tree::Node*> allNodes;
		std::unordered_map<Tree::Node*, size_t> nodeDenseId;
		vector<char> sprPrune, sprEnd, sprNum;
		vector<unsigned long long> markedBits; // allNodes.size() * wordsPerNode

		void setColor(vector<size_t> const& leaves, size_t iColor) noexcept {
			Color& localStepwiseColor = stepwiseColor;
			instr.mapFuncs.emplace_back([leaves, iColor, &localStepwiseColor](size_t iElement) noexcept {
				for (size_t iTaxon : leaves) localStepwiseColor.elementSetTaxonColor(iElement, iTaxon, iColor);
				});
		}

		void clearColor(vector<size_t> const& leaves, size_t iColor) noexcept {
			Color& localStepwiseColor = stepwiseColor;
			instr.mapFuncs.emplace_back([leaves, iColor, &localStepwiseColor](size_t iElement) noexcept {
				for (size_t iTaxon : leaves) localStepwiseColor.elementClearTaxonColor(iElement, iTaxon, iColor);
				});
		}

		void clearSetColor(vector<size_t> const& leaves, size_t iColor, size_t jColor) noexcept {
			Color& localStepwiseColor = stepwiseColor;
			instr.mapFuncs.emplace_back([leaves, iColor, jColor, &localStepwiseColor](size_t iElement) noexcept {
				for (size_t iTaxon : leaves) {
					if constexpr (stepwise_colorable::ELEMENT_CLEAR_AND_SET_TAXON_COLOR<Color>) {
						localStepwiseColor.elementClearAndSetTaxonColor(iElement, iTaxon, iColor, jColor);
					}
					else {
						localStepwiseColor.elementClearTaxonColor(iElement, iTaxon, iColor);
						localStepwiseColor.elementSetTaxonColor(iElement, iTaxon, jColor);
					}
				}
				});
		}

		void computeScore() noexcept {
			Color& localStepwiseColor = stepwiseColor;
			std::function<array<score_t, 3>(size_t)> func = [&localStepwiseColor](size_t iElement) noexcept -> array<score_t, 3> { return Attributes::map(localStepwiseColor, iElement); };
			instr.mapFuncs.emplace_back(func);
			instr.reduceFuncs.emplace_back([](array<score_t, 3> a, array<score_t, 3> b) noexcept -> array<score_t, 3> { return { Attributes::reduce(a[0], b[0]), Attributes::reduce(a[1], b[1]), Attributes::reduce(a[2], b[2]) }; });
			instr.zeros.push_back({ ZERO , ZERO , ZERO });
		}

		array<score_t, 3> getComputedScore() noexcept {
			array<score_t, 3> res = results.front();
			results.pop();
			return res;
		}

		void leaves(Tree::Node* node, vector<size_t>& leafVec) noexcept {
			if (node->get<bool>("spr_prune")) return;
			if (node->isLeaf()) leafVec.push_back(leafId.at(node));
			else {
				leaves(node->leftChild(), leafVec);
				leaves(node->rightChild(), leafVec);
			}
		}

		vector<size_t> leaves(Tree::Node* node) noexcept {
			vector<size_t> leafVec;
			leaves(node, leafVec);
			return leafVec;
		}

		void runCachedInstructions() {
			for (array<score_t, 3> result : threadPool(instr)) results.push(result);
			instr.mapFuncs.clear();
			instr.reduceFuncs.clear();
			instr.zeros.clear();
		}

		template<bool SPR44> void colorSubtree(Tree::Node* node, void annotator(Tree::Node*, score_t, score_t, score_t)) noexcept {
			if (node->get<bool>("spr_prune")) return;
			if (node->isLeaf()) {
				clearSetColor(leaves(node), 0, 2);
				return;
			}

			vector<size_t> rcLeaves = {};
			rcLeaves = leaves(node->rightChild());

			colorSubtree<SPR44>(node->rightChild(), annotator);
			clearSetColor(rcLeaves, 2, 0);
			colorSubtree<SPR44>(node->leftChild(), annotator);

			clearSetColor(rcLeaves, 0, 1);
			computeScore();
			clearSetColor(rcLeaves, 1, 2);

			runCachedInstructions();

			array<score_t, 3> Scores = { ZERO, ZERO, ZERO };
			Scores = getComputedScore();
			auto [left, right, outgroup] = Scores;
			if constexpr (SPR44) node->set(PLACE44, Scores);
			annotator(node, left, right, outgroup);
			return;
		}

		template<bool SPR44> void colorTree(void annotator(Tree::Node*, score_t, score_t, score_t), vector<Tree::Node*> leafId_Slice) noexcept {
			if constexpr (stepwise_colorable::SET_QUADRIPARTITION_MODE<Color>) stepwiseColor.setQuadripartitionMode(true);

			vector<size_t> leaves = {};
			for (auto const& e : leafId) {
				leaves.push_back(e.second);
			}
			setColor(leaves, 0);
			vector<size_t> leaves_slice = {};
			for (auto const& e : leafId_Slice) {
				leaves_slice.push_back(e->get<size_t>(LEAF_ID));
			}
			clearSetColor(leaves_slice, 0, 3);

			colorSubtree<SPR44>(tree.root(), annotator);

			clearSetColor(leaves_slice, 3, 2);
			clearColor(leaves, 2);
			runCachedInstructions();

			if constexpr (stepwise_colorable::SET_QUADRIPARTITION_MODE<Color>) stepwiseColor.setQuadripartitionMode(false);
			return;
		}

		static void dummyAnnotator(Tree::Node*, score_t, score_t, score_t) noexcept {}

	protected:
		vector<pair<typename Color::score_t, Tree::Node*> > ans = {};

		vector<pair<typename Color::score_t, Tree::Node*> > optimalPlacementSubtree(Tree::Node* node, int flag) noexcept {
			string key1 = PLACE44;
			string key2 = PlaceAns;

			if (node->isRoot()) {
				node->set(key2, make_pair(Color::ZERO, node));
				ans.push_back(node->get<pair<typename Color::score_t, Tree::Node*>>(key2));
				if (!node->isLeaf() && !node->get<bool>("spr_prune")) {
					optimalPlacementSubtree(node->leftChild(), 1);
					optimalPlacementSubtree(node->rightChild(), 0);
				}
				return ans;
			}

			if (flag == 1) {
				typename Color::score_t scores = (node->parent())->get<pair<typename Color::score_t, Tree::Node*> >(key2).first - node->parent()->get<array<typename Color::score_t, 3> >(key1)[2] + node->parent()->get<array<typename Color::score_t, 3> >(key1)[0];
				pair<typename Color::score_t, Tree::Node*> ans_pair = { scores, node };
				node->set(key2, ans_pair);
				ans.push_back(ans_pair);
			}
			else if (flag == 0) {
				typename Color::score_t scores = (node->parent())->get<pair<typename Color::score_t, Tree::Node*> >(key2).first - node->parent()->get<array<typename Color::score_t, 3> >(key1)[2] + node->parent()->get<array<typename Color::score_t, 3> >(key1)[1];
				pair<typename Color::score_t, Tree::Node*> ans_pair = { scores, node };
				node->set(key2, ans_pair);
				ans.push_back(ans_pair);
			}

			if (!node->isLeaf() && !node->get<bool>("spr_prune")) {
				optimalPlacementSubtree(node->leftChild(), 1);
				optimalPlacementSubtree(node->rightChild(), 0);
			}
			return ans;
		}

		template<bool SPR44> tuple<score_t, Tree::Node*> optimalPlacement(Tree& tree, Tree::Node* treeSlice, void annotator(Tree::Node*, score_t, score_t, score_t)) noexcept {
			vector<Tree::Node*> leafId_Slice = {};
			treeSlice->subtreeLeaves(leafId_Slice);

			colorTree<SPR44>(annotator, leafId_Slice);

			if constexpr (SPR44) {
				ans.clear();
				optimalPlacementSubtree(tree.root(), -1);

				score_t standard_ans = 0;
				for (int i = 0; i < ans.size(); i++) {
					Tree::Node* node_i = ans[i].second;
					if (node_i->get<bool>("spr_prune")) {
						standard_ans = ans[i].first;
						break;
					}
				}

				auto it = std::max_element(
					ans.begin(),
					ans.end(),
					[](auto const& a, auto const& b) {
						return a.first < b.first;
					}
				);
				(*it).first -= standard_ans;
				return *it;
			}
			return {};
		}

	protected:
		vector<Tree::Node*> node_euler;
		vector<int> depth;
		map<Tree::Node*, int> node_to_num;
		map<int, Tree::Node*> num_to_node;
		vector<vector<int>> lca;
		vector<int> lg2;
		void dfs(Tree::Node* node, int dep, bool cleared) {
			if (!cleared) {
				node_euler.clear();
				node_to_num.clear();
				num_to_node.clear();
				depth.clear();
				allNodes.clear();
				nodeDenseId.clear();
			}
			if (!nodeDenseId.contains(node)) {
				nodeDenseId[node] = allNodes.size();
				allNodes.push_back(node);
			}
			node_euler.push_back(node);
			depth.push_back(dep);
			if (!node_to_num.contains(node)) {
				node_to_num[node] = node_euler.size() - 1;
			}
			num_to_node[node_euler.size() - 1] = node;
			if (!node->isLeaf()) {
				dfs(node->leftChild(), dep + 1, 1);
				node_euler.push_back(node);
				num_to_node[node_euler.size() - 1] = node;
				depth.push_back(dep);
				dfs(node->rightChild(), dep + 1, 1);
				node_euler.push_back(node);
				num_to_node[node_euler.size() - 1] = node;
				depth.push_back(dep);
			}
			return;
		}

		void RMQ() {
			lg2.clear();
			lca.clear();
			int m = node_euler.size();
			lg2.push_back(-1);
			for (int i = 1; i <= m; ++i) {
				lg2.push_back(lg2[i >> 1] + 1);
			}
			for (int i = 0; i <= m - 1; ++i) {
				lca.push_back({ i });
			}
			for (int j = 1; j <= lg2[m]; ++j) {
				for (int i = 0; i + (1 << j) - 1 <= (m - 1); ++i) {
					lca[i].push_back(depth[lca[i][j - 1]] < depth[lca[i + (1 << (j - 1))][j - 1]] ? lca[i][j - 1] : lca[i + (1 << j - 1)][j - 1]);
				}
			}
		}

		Tree::Node* getlca(Tree::Node* p, Tree::Node* r) {
			Tree::Node* lca1;
			Tree::Node* lca2;
			if (node_to_num[p] > node_to_num[r]) {
				int p_first = node_to_num[p];
				int r_first = node_to_num[r];
				int d = lg2[p_first - r_first + 1];
				lca1 = node_euler[lca[r_first][d]];
				lca2 = node_euler[lca[p_first - (1 << d) + 1][d]];
			}
			else {
				int p_first = node_to_num[p];
				int r_first = node_to_num[r];
				int d = lg2[r_first - p_first + 1];
				lca1 = node_euler[lca[p_first][d]];
				lca2 = node_euler[lca[r_first - (1 << d) + 1][d]];
			}
			return depth[node_to_num[lca1]] < depth[node_to_num[lca2]] ? lca1 : lca2;
		}

	protected:
		void setPrune(Tree::Node* node) {
			node->set("spr_prune", false);
			if (node->isLeaf()) return;
			setPrune(node->leftChild());
			setPrune(node->rightChild());
			return;
		}

		vector<tuple<score_t, Tree::Node*, Tree::Node*, bool>> final_ans;
		template<bool SPR44> void regraft(Tree& tree, Tree::Node* tree_change, void annotator(Tree::Node*, score_t, score_t, score_t)) {
			setPrune(tree.root());
			tree_change->set("spr_prune", true);

			tuple<score_t, Tree::Node*> ans1 = optimalPlacement<SPR44>(tree, tree_change, annotator);

			if constexpr (SPR44) {
				Tree::Node* regraft_site = get<1>(ans1);
				bool flagprune = false;
				if (regraft_site && !(regraft_site->get<bool>("spr_prune"))) {
					if (regraft_site->isLeaf()) {
						flagprune = true;
					}
					else if (!(regraft_site->leftChild()->get<bool>("spr_prune") || regraft_site->rightChild()->get<bool>("spr_prune"))) {
						flagprune = true;
					}
				}
				final_ans.push_back(make_tuple(get<0>(ans1), regraft_site, tree_change, flagprune));

				if (!tree_change->isLeaf()) {
					regraft<SPR44>(tree, tree_change->leftChild(), annotator);
					regraft<SPR44>(tree, tree_change->rightChild(), annotator);
				}
			}
		}

	protected:
		vector<pair<typename Color::score_t, Tree::Node*> > ans_root = {};
		// 当前 replicate 下每个节点的 (s0,s1,s2)，由块值展开而来（复用同一块内存）
		vector<array<typename Color::score_t, 3> > replicateValues = {};
		void initBootstrapState(size_t nBootstrap) {
			nBootstraps = nBootstrap;
			wordsPerNode = (nBootstraps + 63) / 64;
			size_t const n = allNodes.size();
			sprPrune.assign(n, 0);
			sprEnd.assign(n, 0);
			sprNum.assign(n, 0);
			markedBits.assign(n * wordsPerNode, 0ULL);
			size_t const nBlocks = bootstrapNBlocks ? bootstrapNBlocks : nBootstraps;
			for (Tree::Node* node : allNodes) {
				bootstrapValues<typename Color::score_t>(node).assign(nBlocks, std::array<typename Color::score_t, 3>{ Color::ZERO, Color::ZERO, Color::ZERO });
			}
			replicateValues.assign(n, std::array<typename Color::score_t, 3>{ Color::ZERO, Color::ZERO, Color::ZERO });
			RMQ();
		}

		void syncPruneDense(Tree::Node* node) {
			sprPrune[nodeDenseId[node]] = node->get<bool>("spr_prune") ? 1 : 0;
			if (node->isLeaf()) return;
			syncPruneDense(node->leftChild());
			syncPruneDense(node->rightChild());
		}

		static bool isTrivialSplit(Tree::Node* node) noexcept {
			if (node->isLeaf()) return true;
			Tree::Node* p = node->parent();
			if (!p) return true;
			if (!p->isRoot()) return false;
			Tree::Node* sib = (p->leftChild() == node) ? p->rightChild() : p->leftChild();
			return sib && sib->isLeaf();
		}

		void get_num(Tree::Node* node) {
			while (!sprEnd[nodeDenseId[node]] && !node->isRoot()) {
				if (!isTrivialSplit(node)) sprNum[nodeDenseId[node]] = 1;
				node = node->parent();
			}
		}

		// 把"每节点 50 个块值"按当前 replicate 的抽样（有放回）累加成一份 (s0,s1,s2)
		void buildReplicateValues(size_t iBootstrap) noexcept {
			static std::vector<size_t> const noBlocks = {};
			auto const& blocks = (iBootstrap < bootstrapBlockIndex.size()) ? bootstrapBlockIndex[iBootstrap] : noBlocks;
			for (size_t i = 0; i < allNodes.size(); ++i) {
				auto const& bv = bootstrapValues<typename Color::score_t>(allNodes[i]);
				typename Color::score_t a0 = Color::ZERO, a1 = Color::ZERO, a2 = Color::ZERO;
				for (size_t iBlock : blocks) {
					if (iBlock >= bv.size()) continue;
					a0 += bv[iBlock][0]; a1 += bv[iBlock][1]; a2 += bv[iBlock][2];
				}
				replicateValues[i] = { a0, a1, a2 };
			}
		}

		void collectPlaceans(Tree::Node* node, typename Color::score_t parentScore, array<typename Color::score_t, 3> const& parentVals, int flag, size_t iBootstrap) {
			typename Color::score_t dp = Color::ZERO;
			if (!node->isRoot()) dp = parentScore - parentVals[2] + parentVals[(flag == 1) ? 0 : 1];
			ans_root.push_back({ dp, node });
			if (!node->isLeaf() && !sprPrune[nodeDenseId[node]]) {
				array<typename Color::score_t, 3> const& myVals = replicateValues[nodeDenseId[node]];
				collectPlaceans(node->leftChild(), dp, myVals, 1, iBootstrap);
				collectPlaceans(node->rightChild(), dp, myVals, 0, iBootstrap);
			}
		}

		void markCutForBootstrap(Tree::Node* treeSlice, size_t iBootstrap) {
			std::fill(sprNum.begin(), sprNum.end(), (char)0);
			std::fill(sprEnd.begin(), sprEnd.end(), (char)0);
			ans_root.clear();
			buildReplicateValues(iBootstrap);
			array<typename Color::score_t, 3> const zero = { Color::ZERO, Color::ZERO, Color::ZERO };
			collectPlaceans(tree.root(), Color::ZERO, zero, -1, iBootstrap);
			typename Color::score_t standard = Color::ZERO;
			for (auto const& [s, nd] : ans_root) {
				if (sprPrune[nodeDenseId[nd]]) { standard = s; break; }
			}
			Tree::Node* const oldParent = treeSlice->parent();
			Tree::Node* oldSibling = nullptr;
			if (oldParent) oldSibling = (oldParent->leftChild() == treeSlice) ? oldParent->rightChild() : oldParent->leftChild();
			for (auto const& [s, nd] : ans_root) {
				if (sprPrune[nodeDenseId[nd]]) continue;
				if (nd == oldParent || nd == oldSibling) continue;
				if (s >= standard + Color::EPSILON) {
					Tree::Node* const lca = getlca(treeSlice, nd);
					sprEnd[nodeDenseId[lca]] = 1;
					if (!treeSlice->isRoot()) get_num(treeSlice->parent());
					if (nd->parent()) get_num(nd->parent());
					sprEnd[nodeDenseId[lca]] = 0;
				}
			}
			unsigned long long const mask = 1ULL << (iBootstrap % 64);
			size_t const word = iBootstrap / 64;
			for (size_t i = 0; i < allNodes.size(); ++i) {
				if (sprNum[i]) markedBits[i * wordsPerNode + word] |= mask;
			}
		}

		void annotateCuts(Tree::Node* treeSlice, void annotator(Tree::Node*, score_t, score_t, score_t)) {
			setPrune(tree.root());
			treeSlice->set("spr_prune", true);
			syncPruneDense(tree.root());
			{
				vector<Tree::Node*> sliceLeaves;
				treeSlice->subtreeLeaves(sliceLeaves);
				colorTree<false>(annotator, sliceLeaves);
			}
			for (size_t iBootstrap = 0; iBootstrap < nBootstraps; ++iBootstrap) {
				markCutForBootstrap(treeSlice, iBootstrap);
			}
			treeSlice->set("spr_prune", false);
			if (!treeSlice->isLeaf()) {
				annotateCuts(treeSlice->leftChild(), annotator);
				annotateCuts(treeSlice->rightChild(), annotator);
			}
		}

		void finishBootstrapSupport(size_t nBootstrap) {
			for (size_t i = 0; i < allNodes.size(); ++i) {
				size_t cnt = 0;
				for (size_t b = 0; b < nBootstraps; ++b) {
					if (((markedBits[i * wordsPerNode + b / 64] >> (b % 64)) & 1ULL) == 0) cnt++;
				}
				double const value = (nBootstrap == 0) ? 0.0 : (double)cnt * 100.0 / (double)nBootstrap;
				allNodes[i]->set(BOOTSTRAP_SUPPORT_KEY, value);
			}
		}

	protected:
		struct BatchMove {
			score_t gain;
			size_t regraftId;
			size_t pruneId;
		};

		// Collect all node dense IDs affected by pruning pruneNode and regrafting above regraftNode:
		//   1) entire pruned subtree(pruneNode)
		//   2) pruneNode's parent (deleted by pruneAbove), sibling, and grandparent
		//   3) regraftNode and regraftNode's parent
		//   4) full tree path pruneNode -> lca(pruneNode, regraftNode) -> regraftNode, plus lca's parent
		// Disjoint affected sets guarantee pointer safety, order independence, and edge/vertex disjointness.
		void collectAffectedNodes(Tree::Node* pruneNode, Tree::Node* regraftNode, vector<size_t>& out) {
			out.clear();
			auto pushNode = [&](Tree::Node* nd) {
				if (nd != nullptr) out.push_back(nodeDenseId.at(nd));
			};
			// 1) entire pruned subtree
			vector<Tree::Node*> stk = { pruneNode };
			while (!stk.empty()) {
				Tree::Node* cur = stk.back();
				stk.pop_back();
				pushNode(cur);
				if (!cur->isLeaf()) {
					stk.push_back(cur->leftChild());
					stk.push_back(cur->rightChild());
				}
			}
			// 2) prune neighborhood
			Tree::Node* p = pruneNode->parent();
			if (p != nullptr) {
				pushNode(p);
				Tree::Node* sib = (p->leftChild() == pruneNode) ? p->rightChild() : p->leftChild();
				pushNode(sib);
				pushNode(p->parent());
			}
			// 3) regraft neighborhood
			pushNode(regraftNode);
			pushNode(regraftNode->parent());
			// 4) path to LCA
			Tree::Node* w = getlca(pruneNode, regraftNode);
			for (Tree::Node* cur = pruneNode; cur != nullptr; cur = cur->parent()) {
				pushNode(cur);
				if (cur == w) break;
			}
			for (Tree::Node* cur = regraftNode; cur != nullptr; cur = cur->parent()) {
				pushNode(cur);
				if (cur == w) break;
			}
			if (w != nullptr) pushNode(w->parent());
		}

		vector<BatchMove> selectDisjointBatch(bool singleOnly) {
			vector<BatchMove> result;
			vector<tuple<score_t, Tree::Node*, Tree::Node*>> cands;
			cands.reserve(final_ans.size());
			for (auto const& item : final_ans) {
				score_t g = get<0>(item);
				Tree::Node* v = get<1>(item);
				Tree::Node* u = get<2>(item);
				bool ok = get<3>(item);
				if (!ok || !u || !v || u->isRoot()) continue;
				if (!(g > Color::ZERO)) continue;
				Tree::Node* p = u->parent();
				if (p != nullptr) {
					Tree::Node* sib = (p->leftChild() == u) ? p->rightChild() : p->leftChild();
					if (v == p || v == sib) continue;
				}
				cands.emplace_back(g, v, u);
			}
			if (cands.empty()) return result;

			std::sort(cands.begin(), cands.end(), [&](auto const& a, auto const& b) {
				if (get<0>(a) != get<0>(b)) return get<0>(a) > get<0>(b);
				size_t ua = nodeDenseId.at(get<2>(a)), ub = nodeDenseId.at(get<2>(b));
				if (ua != ub) return ua < ub;
				return nodeDenseId.at(get<1>(a)) < nodeDenseId.at(get<1>(b));
			});

			if (singleOnly) {
				result.push_back(BatchMove{ get<0>(cands[0]), nodeDenseId.at(get<1>(cands[0])), nodeDenseId.at(get<2>(cands[0])) });
				return result;
			}

			RMQ();
			vector<char> used(allNodes.size(), 0);
			vector<size_t> affected;
			affected.reserve(64);
			for (auto const& [g, v, u] : cands) {
				collectAffectedNodes(u, v, affected);
				bool conflict = false;
				for (size_t id : affected) {
					if (used[id]) { conflict = true; break; }
				}
				if (conflict) continue;
				for (size_t id : affected) used[id] = 1;
				result.push_back(BatchMove{ g, nodeDenseId.at(v), nodeDenseId.at(u) });
			}
			return result;
		}

		template<bool SPR44> vector<BatchMove> optimalSpr44Batch(void annotator(Tree::Node*, score_t, score_t, score_t), bool singleOnly) noexcept {
			dfs(tree.root(), 0, 0);
			if constexpr (SPR44) {
				final_ans.clear();
				regraft<SPR44>(tree, tree.root()->leftChild(), annotator);
				regraft<SPR44>(tree, tree.root()->rightChild(), annotator);
				return selectDisjointBatch(singleOnly);
			}
			return {};
		}

		template<bool SPR44> tuple<score_t, Tree::Node*, Tree::Node*, bool> optimalSpr44(void annotator(Tree::Node*, score_t, score_t, score_t), size_t N_BOOTSTRAPS) noexcept {
			dfs(tree.root(), 0, 0);
			if constexpr (SPR44) {
				final_ans.clear();
				regraft<SPR44>(tree, tree.root()->leftChild(), annotator);
				regraft<SPR44>(tree, tree.root()->rightChild(), annotator);
				auto it = std::max_element(
					final_ans.begin(),
					final_ans.end(),
					[](auto const& a, auto const& b) {
						return std::get<0>(a) < std::get<0>(b);
					}
				);
				return *it;
			}
			else {
				initBootstrapState(N_BOOTSTRAPS);
				annotateCuts(tree.root()->leftChild(), annotator);
				annotateCuts(tree.root()->rightChild(), annotator);
				finishBootstrapSupport(N_BOOTSTRAPS);
			}
			return {};
		}

		void refreshLeafCache() noexcept {
			tree.makeLeftHeavyByLeafCount();
			leafId.clear();
			for (Tree::Node* node : tree.leaves()) leafId[node] = std::any_cast<size_t>(node->get(LEAF_ID));
			final_ans.clear();
			allNodes.clear();
			nodeDenseId.clear();
			node_euler.clear();
			depth.clear();
			node_to_num.clear();
			num_to_node.clear();
			lca.clear();
			lg2.clear();
		}

	public:
		StepwiseColorQuadripartitionScore_SPR44(Color& stepwiseColor, ThreadPool& threadPool, Tree& tree, int verbose = common::LogInfo::DEFAULT_VERBOSE) : stepwiseColor(stepwiseColor), threadPool(threadPool), tree(tree), LogInfo(verbose) {
			refreshLeafCache();
		}

		void labelTree(size_t N_BOOTSTRAPS) noexcept { optimalSpr44<false>(Attributes::annotate, N_BOOTSTRAPS); }
	};



	template<STEPWISE_COLOR_SPR44_ATTRIBUTES Attributes> class StepwiseColorSPR44 : public StepwiseColorQuadripartitionScore_SPR44<Attributes> {
	public:
		using Color = Attributes::Color;
		using score_t = Color::score_t;
		using ThreadPool = thread_pool::ThreadPool<array<score_t, 3>, Attributes::template Scheduler>;
		using Tree = common::AnnotatedBinaryTree;
		using BatchMove = typename StepwiseColorQuadripartitionScore_SPR44<Attributes>::BatchMove;
		static inline score_t const ZERO = Color::ZERO;
		static inline score_t constexpr EPSILON = Color::EPSILON;

	private:
		static string fmtScore(score_t v) {
			std::ostringstream oss;
			oss << std::setprecision(12) << v;
			return oss.str();
		}

		static string fmtRatio(double v, int prec) {
			std::ostringstream oss;
			oss << std::fixed << std::setprecision(prec) << v;
			return oss.str();
		}

		// Self-contained exact tree scoring reusing the existing stepwiseColor & threadPool
		// (zero extra ThreadPool spawned, zero changes needed outside spr44.hpp).
		score_t scoreTreeSelf(Tree& t) noexcept {
			t.makeLeftHeavyByLeafCount();
			vector<size_t> allLeaves;
			allLeaves.reserve(this->leafId.size());
			for (Tree::Node* nd : t.leaves()) allLeaves.push_back(std::any_cast<size_t>(nd->get(this->LEAF_ID)));
			this->setColor(allLeaves, 0);
			vector<Tree::Node*> internalNodes;
			internalNodes.reserve(allLeaves.size());

			auto dfsScore = [&](auto&& self, Tree::Node* node) -> vector<size_t> {
				vector<size_t> lv;
				if (node->isLeaf()) {
					lv.push_back(std::any_cast<size_t>(node->get(this->LEAF_ID)));
					this->clearSetColor(lv, 0, 2);
					return lv;
				}
				vector<size_t> rc = self(self, node->rightChild());
				this->clearSetColor(rc, 2, 0);
				lv = self(self, node->leftChild());
				this->clearSetColor(rc, 0, 1);

				internalNodes.push_back(node);
				Color& localSC = this->stepwiseColor;
				std::function<array<score_t, 3>(size_t)> mapFn = [&localSC](size_t iElement) noexcept -> array<score_t, 3> {
					return { localSC.elementScore(iElement), ZERO, ZERO };
				};
				this->instr.mapFuncs.emplace_back(std::move(mapFn));
				this->instr.reduceFuncs.emplace_back([](array<score_t, 3> a, array<score_t, 3> b) noexcept -> array<score_t, 3> {
					return { a[0] + b[0], ZERO, ZERO };
				});
				this->instr.zeros.push_back({ ZERO, ZERO, ZERO });

				this->clearSetColor(rc, 1, 2);
				lv.insert(lv.end(), rc.begin(), rc.end());
				return lv;
			};

			dfsScore(dfsScore, t.root());
			this->clearColor(allLeaves, 2);
			score_t total = ZERO;
			auto results = this->threadPool(this->instr);
			for (size_t i = 0; i < results.size(); ++i) {
				if (i < internalNodes.size()) internalNodes[i]->set(Tree::TRIPARTITION_SCORE, results[i][0]);
				total += results[i][0];
			}
			this->instr.mapFuncs.clear();
			this->instr.reduceFuncs.clear();
			this->instr.zeros.clear();
			t[Tree::SCORE] = total;
			return total;
		}

		bool applyPrefixMoves(vector<BatchMove> const& batch, size_t K, size_t expectedLeaves, Tree& outTrial) noexcept {
			outTrial = this->tree.deepCopy();
			vector<Tree::Node*> trialNodes;
			trialNodes.reserve(this->allNodes.size());
			outTrial.root()->subtreeNodes(trialNodes);
			if (trialNodes.size() != this->allNodes.size()) return false;
			for (size_t i = 0; i < K; ++i) {
				Tree sub = trialNodes[batch[i].pruneId]->pruneAbove();
				trialNodes[batch[i].regraftId]->regraftAbove(sub);
			}
			return outTrial.leaves().size() == expectedLeaves;
		}

	public:
		StepwiseColorSPR44(Color& stepwiseColor, ThreadPool& threadPool, Tree& tree, int verbose = common::LogInfo::DEFAULT_VERBOSE) : StepwiseColorQuadripartitionScore_SPR44<Attributes>(stepwiseColor, threadPool, tree, verbose) {}

		void spr_place() noexcept {
			// Refresh leaf cache so the same StepwiseColorSPR44 instance can be reused safely across rounds.
			this->refreshLeafCache();
			auto batch = this->template optimalSpr44Batch<true>(this->dummyAnnotator, false);
			if (batch.empty()) {
				this->log() << "[BatchSPR44] no positive candidate" << std::endl;
				return;
			}

			// Unified whole-tree verification for all batch sizes (K >= 1):
			// calibrates exact model scale (e.g. 1x in ASTRAL, 4x in CASTER) from K=1 so fill is scale-invariant,
			// catches sub-EPSILON quadripartition gains whose whole-tree gain exceeds EPSILON, and guarantees
			// every accepted batch is strictly at least as good as the top-1 single move.
			Tree baseCopy = this->tree.deepCopy();
			score_t const baseScore = scoreTreeSelf(baseCopy);
			size_t const expectedLeaves = this->leafId.size();
			size_t const maxBatch = batch.size();

			Tree trial1;
			score_t top1Gain = ZERO;
			bool top1Ok = applyPrefixMoves(batch, 1, expectedLeaves, trial1);
			if (top1Ok) {
				top1Gain = scoreTreeSelf(trial1) - baseScore;
			}

			auto logNotAccepted = [&]() {
				if (top1Ok && top1Gain > ZERO) {
					this->log() << "[BatchSPR44] below epsilon (top1_actual=" << fmtScore(top1Gain)
						<< " <= " << fmtScore(EPSILON) << ")" << std::endl;
				}
				else {
					this->log() << "[BatchSPR44] no positive verified move (top1_actual=" << fmtScore(top1Gain) << ")" << std::endl;
				}
			};

			if (maxBatch == 1) {
				if (top1Ok && top1Gain > EPSILON) {
					this->log() << "[BatchSPR44] ACCEPT K=1/1 pred=" << fmtScore(batch[0].gain)
						<< " actual=" << fmtScore(top1Gain) << std::endl;
					this->tree = std::move(trial1);
					this->refreshLeafCache();
				}
				else {
					logNotAccepted();
				}
				return;
			}

			double const scale = (top1Ok && top1Gain > ZERO && batch[0].gain > ZERO)
				? (double)top1Gain / (double)batch[0].gain
				: 1.0;

			size_t K = maxBatch;
			while (K >= 2) {
				Tree trial;
				if (applyPrefixMoves(batch, K, expectedLeaves, trial)) {
					score_t predGain = ZERO;
					for (size_t i = 0; i < K; ++i) predGain += batch[i].gain;
					score_t trialScore = scoreTreeSelf(trial);
					score_t actualGain = trialScore - baseScore;
					double expectedGain = scale * (double)predGain;
					double normFill = (expectedGain > 0.0) ? (double)actualGain / expectedGain : 0.0;
					bool beatsTop1 = (!top1Ok || actualGain >= top1Gain);
					bool passFill = (top1Gain <= ZERO || normFill >= 0.5);
					if (actualGain > EPSILON && beatsTop1 && passFill) {
						this->log() << "[BatchSPR44] ACCEPT K=" << K << "/" << maxBatch
							<< " pred=" << fmtScore(predGain) << " scale=" << fmtRatio(scale, 2)
							<< " actual=" << fmtScore(actualGain) << " fill=" << fmtRatio(normFill, 3) << std::endl;
						this->tree = std::move(trial);
						this->refreshLeafCache();
						return;
					}
					this->log() << "[BatchSPR44] reject K=" << K << "/" << maxBatch
						<< " pred=" << fmtScore(predGain) << " actual=" << fmtScore(actualGain)
						<< " fill=" << fmtRatio(normFill, 3) << ", halving" << std::endl;
				}
				K /= 2;
			}

			// Fallback to K=1 if all multi-move prefixes were rejected.
			if (top1Ok && top1Gain > EPSILON) {
				this->log() << "[BatchSPR44] ACCEPT K=1/" << maxBatch << " pred=" << fmtScore(batch[0].gain)
					<< " actual=" << fmtScore(top1Gain) << " (fallback)" << std::endl;
				this->tree = std::move(trial1);
				this->refreshLeafCache();
			}
			else {
				logNotAccepted();
			}
			return;
		}
	};

};
#endif