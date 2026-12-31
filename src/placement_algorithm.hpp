#ifndef PLACEMENT_ALGORITHM_HPP
#define PLACEMENT_ALGORITHM_HPP

#include "common.hpp"
#include "stepwise_colorable.hpp"
#include "threadpool.hpp"

namespace placement_algorithm{

using std::size_t;
using std::string;
using std::vector;

template<class T> concept PLACEMENT_ALGORITHM = requires(T t, typename T::Color & color, typename T::ThreadPool & threadPool, common::AnnotatedBinaryTree & tree, std::size_t index, typename T::score_t score, int verbose) {
	requires std::derived_from<T, common::LogInfo>;
	requires std::integral<typename T::score_t> || std::floating_point<typename T::score_t>;
	requires std::same_as<typename T::score_t, typename T::Color::score_t>;
	requires std::same_as<typename T::score_t, typename T::ThreadPool::score_t>;
	requires thread_pool::THREAD_POOL<typename T::ThreadPool>;
	{ T{ color, threadPool, tree, verbose } };
	{ t.scoreTree() } noexcept -> std::same_as<typename T::score_t>;
	{ t.optimalPlacement(index) } noexcept -> std::same_as<typename T::Tree::Node*>;
	{ t.place(index) } noexcept;
};

template<class Attributes> concept STEPWISE_COLOR_PLACEMENT_ATTRIBUTES = requires{
	requires stepwise_colorable::STEPWISE_COLORABLE<typename Attributes::Color>;
	requires thread_pool::SCHEDULER<Attributes::template Scheduler, typename Attributes::Color::score_t>;
};

template<stepwise_colorable::STEPWISE_COLORABLE SC> struct StepwiseColorPlacementDefaultAttributes{
	using Color = SC;
	template<typename T> using Scheduler = thread_pool::SimpleScheduler<T>;
};

ChangeLog logStepwiseColorPlacement("StepwiseColorPlacement",
	"2026-02-02", "Chao Zhang", "Refactoring for conciseness", "patch",
	"2026-02-26", "Chao Zhang", "Supporting elementClearAndSetTaxonColor", "patch",
	"2026-12-30", "Chao Zhang", "Batch backbone placements in optimalPlacements", "patch",
	"2026-12-31", "Chao Zhang", "Move leaf vector into color instruction captures", "patch");

template<STEPWISE_COLOR_PLACEMENT_ATTRIBUTES Attributes> class StepwiseColorPlacement : public common::LogInfo {
public:
	using Color = Attributes::Color;
	using score_t = Color::score_t;
	using ThreadPool = thread_pool::ThreadPool<score_t, Attributes::template Scheduler>;
	using Tree = common::AnnotatedBinaryTree;
	static inline string const NO_PLACE = Tree::TRIPARTITION_SCORE;
	static inline string const PLACE_ABOVE = "PLACE_ABOVE";
	static inline string const PLACE_LEFT = "PLACE_LEFT";
	static inline string const PLACE_RIGHT = "PLACE_RIGHT";
	static inline string const NEW_NODE = "NEW_NODE";
	static inline string const SCORE_OVER = "SCORE_OVER";
	static inline string const SCORE_WITHIN = "SCORE_WITHIN";
	static inline string const LEAF_ID = Tree::LEAF_ID;
	static inline score_t constexpr ZERO = Color::ZERO;

private:
	Color &stepwiseColor;
	ThreadPool &threadPool;
	Tree &tree;
	thread_pool::Instruction<score_t> instr;
	std::queue<score_t> results;
	std::unordered_map<Tree::Node*, size_t> leafId;
	
	void setColor(vector<size_t> leaves, size_t iColor) noexcept{
		Color &localStepwiseColor = stepwiseColor;
		instr.mapFuncs.emplace_back([leaves = std::move(leaves), iColor, &localStepwiseColor](size_t iElement) noexcept{
			for (size_t iTaxon: leaves) localStepwiseColor.elementSetTaxonColor(iElement, iTaxon, iColor);
		});
	}
	
	void clearColor(vector<size_t> leaves, size_t iColor) noexcept{
		Color &localStepwiseColor = stepwiseColor;
		instr.mapFuncs.emplace_back([leaves = std::move(leaves), iColor, &localStepwiseColor](size_t iElement) noexcept{
			for (size_t iTaxon: leaves) localStepwiseColor.elementClearTaxonColor(iElement, iTaxon, iColor);
		});
	}
	
	void clearSetColor(vector<size_t> leaves, size_t iColor, size_t jColor) noexcept{
		Color &localStepwiseColor = stepwiseColor;
		instr.mapFuncs.emplace_back([leaves = std::move(leaves), iColor, jColor, &localStepwiseColor](size_t iElement) noexcept {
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
	
	void computeScore() noexcept{
		Color& localStepwiseColor = stepwiseColor;
		std::function<score_t(size_t)> func = [&localStepwiseColor](size_t iElement) noexcept -> score_t{ return localStepwiseColor.elementScore(iElement); };
		instr.mapFuncs.emplace_back(func);
		instr.reduceFuncs.emplace_back([](score_t a, score_t b) noexcept -> score_t{ return a + b; });
		instr.zeros.push_back(ZERO);
	}

	score_t getComputedScore() noexcept {
		score_t res = results.front();
		results.pop();
		return res;
	}

	template<bool isPlacement> vector<size_t> colorSubtreeSet(Tree::Node* node, vector<size_t> const& newTaxon) noexcept{
		vector<size_t> leaves;
		if (node->isLeaf()) {
			leaves.push_back(leafId.at(node));
			clearSetColor(leaves, 0, 2);
		}
		else {
			vector<size_t> rcLeaves = colorSubtreeSet<isPlacement>(node->rightChild(), newTaxon);
			clearSetColor(rcLeaves, 2, 0);
			leaves = colorSubtreeSet<isPlacement>(node->leftChild(), newTaxon);
			clearSetColor(rcLeaves, 0, 1);
			if constexpr (isPlacement) {
				clearSetColor(newTaxon, 0, 1);
				computeScore(); // PLACE_RIGHT
				clearSetColor(newTaxon, 1, 2);
				computeScore(); // PLACE_LEFT
				clearSetColor(newTaxon, 2, 0);
				computeScore(); // PLACE_ABOVE
			}
			else computeScore(); // NO_PLACE
			clearSetColor(rcLeaves, 1, 2);
			for (size_t iTaxon : rcLeaves) leaves.push_back(iTaxon);
		}
		if constexpr (isPlacement) {
			clearSetColor(newTaxon, 0, 1);
			computeScore(); // NEW_NODE
			clearSetColor(newTaxon, 1, 0);
		}
		return leaves;
	}

	template<bool isPlacement> void colorSubtreeGet(Tree::Node* node) noexcept {
		if (!node->isLeaf()){
			colorSubtreeGet<isPlacement>(node->rightChild());
			colorSubtreeGet<isPlacement>(node->leftChild());
			if constexpr (isPlacement) {
				node->set(PLACE_RIGHT, getComputedScore());
				node->set(PLACE_LEFT, getComputedScore());
				node->set(PLACE_ABOVE, getComputedScore());
			}
			else node->set(NO_PLACE, getComputedScore());
		}
		if constexpr (isPlacement) node->set(NEW_NODE, getComputedScore());
	}
	
	template<bool isPlacement> void labelTree(size_t iNewTaxon = -1) noexcept{
		vector<size_t> leaves, newTaxon;
		if constexpr (isPlacement) newTaxon.push_back(iNewTaxon);
		for (auto const &e : leafId) leaves.push_back(e.second);
		setColor(leaves, 0);
		setColor(newTaxon, 0);
		colorSubtreeSet<isPlacement>(tree.root(), newTaxon);
		clearColor(leaves, 2);
		clearColor(newTaxon, 0);
		for (score_t result: threadPool(instr)) results.push(result);
		colorSubtreeGet<isPlacement>(tree.root());
	}
	
	score_t scoreSubtree(Tree::Node* node) noexcept{
		if (node->isLeaf()) return ZERO;
		return scoreSubtree(node->leftChild()) + scoreSubtree(node->rightChild()) + node->get<score_t>(NO_PLACE);
	}

	std::tuple<score_t, score_t, Tree::Node*> optimalPlacementSubtree(Tree::Node* node) noexcept{
		score_t newNodeScore = node->get<score_t>(NEW_NODE);
		if (node->isLeaf()) return std::make_tuple(ZERO, newNodeScore, node);

		std::tuple<score_t, score_t, Tree::Node*> left = optimalPlacementSubtree(node->leftChild());
		std::tuple<score_t, score_t, Tree::Node*> right = optimalPlacementSubtree(node->rightChild());
		score_t placeLeftScore = node->get<score_t>(PLACE_LEFT);
		score_t placeRightScore = node->get<score_t>(PLACE_RIGHT);
		score_t placeAboveScore = node->get<score_t>(PLACE_ABOVE);

		score_t dpOver = std::get<0>(left) + std::get<0>(right) + placeAboveScore;
		score_t dpAbove = dpOver + newNodeScore;
		score_t dpLeft = std::get<1>(left) + std::get<0>(right) + placeLeftScore;
		score_t dpRight = std::get<0>(left) + std::get<1>(right) + placeRightScore;
		score_t dpMax = std::max({ dpAbove, dpLeft, dpRight });
		return std::make_tuple(dpOver, dpMax, (dpAbove == dpMax) ? node : (dpLeft == dpMax) ? std::get<2>(left) : std::get<2>(right));
	}

	void setSingleTaxonColor(size_t iTaxon, size_t iColor) noexcept {
		Color& localStepwiseColor = stepwiseColor;
		instr.mapFuncs.emplace_back([iTaxon, iColor, &localStepwiseColor](size_t iElement) noexcept {
			localStepwiseColor.elementSetTaxonColor(iElement, iTaxon, iColor);
		});
	}

	void clearSingleTaxonColor(size_t iTaxon, size_t iColor) noexcept {
		Color& localStepwiseColor = stepwiseColor;
		instr.mapFuncs.emplace_back([iTaxon, iColor, &localStepwiseColor](size_t iElement) noexcept {
			localStepwiseColor.elementClearTaxonColor(iElement, iTaxon, iColor);
		});
	}

	void clearSetSingleTaxonColor(size_t iTaxon, size_t iColor, size_t jColor) noexcept {
		Color& localStepwiseColor = stepwiseColor;
		instr.mapFuncs.emplace_back([iTaxon, iColor, jColor, &localStepwiseColor](size_t iElement) noexcept {
			if constexpr (stepwise_colorable::ELEMENT_CLEAR_AND_SET_TAXON_COLOR<Color>) {
				localStepwiseColor.elementClearAndSetTaxonColor(iElement, iTaxon, iColor, jColor);
			}
			else {
				localStepwiseColor.elementClearTaxonColor(iElement, iTaxon, iColor);
				localStepwiseColor.elementSetTaxonColor(iElement, iTaxon, jColor);
			}
		});
	}

	struct BatchNodeInfo {
		Tree::Node* node = nullptr;
		size_t lcIdx = (size_t)-1;
		size_t rcIdx = (size_t)-1;
		bool isLeaf = true;
	};

	size_t buildBatchPostOrder(Tree::Node* node, vector<BatchNodeInfo>& nodes) noexcept {
		if (node->isLeaf()) {
			size_t const idx = nodes.size();
			nodes.push_back(BatchNodeInfo{ node, (size_t)-1, (size_t)-1, true });
			return idx;
		}
		size_t const rcIdx = buildBatchPostOrder(node->rightChild(), nodes);
		size_t const lcIdx = buildBatchPostOrder(node->leftChild(), nodes);
		size_t const idx = nodes.size();
		nodes.push_back(BatchNodeInfo{ node, lcIdx, rcIdx, false });
		return idx;
	}

	vector<size_t> colorSubtreeBatchSet(Tree::Node* node, vector<size_t> const& newTaxa, size_t qBegin, size_t qEnd) noexcept {
		vector<size_t> leaves;
		if (node->isLeaf()) {
			leaves.push_back(leafId.at(node));
			clearSetColor(leaves, 0, 2);
		}
		else {
			vector<size_t> rcLeaves = colorSubtreeBatchSet(node->rightChild(), newTaxa, qBegin, qEnd);
			clearSetColor(rcLeaves, 2, 0);
			leaves = colorSubtreeBatchSet(node->leftChild(), newTaxa, qBegin, qEnd);
			clearSetColor(rcLeaves, 0, 1);
			for (size_t qi = qBegin; qi < qEnd; ++qi) {
				size_t const q = newTaxa[qi];
				setSingleTaxonColor(q, 1);
				computeScore(); // PLACE_RIGHT
				clearSetSingleTaxonColor(q, 1, 2);
				computeScore(); // PLACE_LEFT
				clearSetSingleTaxonColor(q, 2, 0);
				computeScore(); // PLACE_ABOVE
				clearSingleTaxonColor(q, 0);
			}
			clearSetColor(rcLeaves, 1, 2);
			for (size_t iTaxon : rcLeaves) leaves.push_back(iTaxon);
		}
		for (size_t qi = qBegin; qi < qEnd; ++qi) {
			size_t const q = newTaxa[qi];
			setSingleTaxonColor(q, 1);
			computeScore(); // NEW_NODE
			clearSingleTaxonColor(q, 1);
		}
		return leaves;
	}

public:
	StepwiseColorPlacement(Color& stepwiseColor, ThreadPool& threadPool, Tree& tree, int verbose = common::LogInfo::DEFAULT_VERBOSE) : stepwiseColor(stepwiseColor), threadPool(threadPool), tree(tree), LogInfo(verbose) {
		tree.makeLeftHeavyByLeafCount();
		for (Tree::Node* node : tree.leaves()) leafId[node] = std::any_cast<size_t>(node->get(LEAF_ID));
	}

	score_t scoreTree() noexcept {
		labelTree<false>();
		score_t score = scoreSubtree(tree.root());
		tree[Tree::SCORE] = score;
		return score;
	}

	Tree::Node* optimalPlacement(size_t iNewTaxon) noexcept {
		labelTree<true>(iNewTaxon);
		return std::get<2>(optimalPlacementSubtree(tree.root()));
	}

	vector<Tree::Node*> optimalPlacements(vector<size_t> const& newTaxa) noexcept {
		vector<Tree::Node*> out(newTaxa.size(), nullptr);
		if (newTaxa.empty() || tree.empty()) return out;

		vector<BatchNodeInfo> postNodes;
		size_t const rootIdx = buildBatchPostOrder(tree.root(), postNodes);
		size_t const nNodes = postNodes.size();

		vector<size_t> backboneLeaves;
		backboneLeaves.reserve(leafId.size());
		for (auto const& e : leafId) backboneLeaves.push_back(e.second);

		static constexpr size_t BATCH_SIZE = 64;
		vector<score_t> pRight, pLeft, pAbove, pNew, dpOver(nNodes), dpMax(nNodes);
		vector<Tree::Node*> dpBest(nNodes);

		for (size_t qBegin = 0; qBegin < newTaxa.size(); qBegin += BATCH_SIZE) {
			size_t const qEnd = std::min(newTaxa.size(), qBegin + BATCH_SIZE);
			size_t const bLen = qEnd - qBegin;

			instr.mapFuncs.clear();
			instr.reduceFuncs.clear();
			instr.zeros.clear();

			setColor(backboneLeaves, 0);
			colorSubtreeBatchSet(tree.root(), newTaxa, qBegin, qEnd);
			clearColor(backboneLeaves, 2);

			vector<score_t> const rawScores = threadPool(instr);
			instr.mapFuncs.clear();
			instr.reduceFuncs.clear();
			instr.zeros.clear();

			pRight.assign(nNodes * bLen, ZERO);
			pLeft.assign(nNodes * bLen, ZERO);
			pAbove.assign(nNodes * bLen, ZERO);
			pNew.assign(nNodes * bLen, ZERO);

			size_t cursor = 0;
			for (size_t u = 0; u < nNodes; ++u) {
				if (!postNodes[u].isLeaf) {
					for (size_t k = 0; k < bLen; ++k) {
						pRight[u * bLen + k] = rawScores[cursor++];
						pLeft[u * bLen + k] = rawScores[cursor++];
						pAbove[u * bLen + k] = rawScores[cursor++];
					}
				}
				for (size_t k = 0; k < bLen; ++k) {
					pNew[u * bLen + k] = rawScores[cursor++];
				}
			}

			for (size_t k = 0; k < bLen; ++k) {
				for (size_t u = 0; u < nNodes; ++u) {
					BatchNodeInfo const& info = postNodes[u];
					score_t const newNodeScore = pNew[u * bLen + k];
					if (info.isLeaf) {
						dpOver[u] = ZERO;
						dpMax[u] = newNodeScore;
						dpBest[u] = info.node;
					}
					else {
						size_t const l = info.lcIdx, r = info.rcIdx;
						score_t const over = dpOver[l] + dpOver[r] + pAbove[u * bLen + k];
						score_t const above = over + newNodeScore;
						score_t const left = dpMax[l] + dpOver[r] + pLeft[u * bLen + k];
						score_t const right = dpOver[l] + dpMax[r] + pRight[u * bLen + k];
						score_t const best = std::max({ above, left, right });
						dpOver[u] = over;
						dpMax[u] = best;
						dpBest[u] = (above == best) ? info.node : (left == best) ? dpBest[l] : dpBest[r];
					}
				}
				out[qBegin + k] = dpBest[rootIdx];
			}
		}
		return out;
	}

	void place(size_t iNewTaxon) noexcept {
		optimalPlacement(iNewTaxon)->emplaceAbove(LEAF_ID, iNewTaxon);
	}
};


};
#endif