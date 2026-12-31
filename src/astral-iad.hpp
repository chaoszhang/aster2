#ifndef ASTRAL_IAD_HPP
#define ASTRAL_IAD_HPP

#include "stepwise_colorable.hpp"
#include "quadripartition_support.hpp"
#include "quadripartition_support_spr44.hpp"

namespace astral_iad {

using std::size_t;
using std::views::iota;
using std::vector;
using std::array;
using std::string;
using std::unique_ptr;
using std::shared_ptr;

ChangeLog logColor("Color",
	"2026-12-31", "Chao Zhang", "Narrow node index to int, lazily allocate quad nodes, free input trees on convert", "patch");

template<class Attributes> concept STEPWISE_COLOR_ATTRIBUTES = requires
{
	requires std::integral<typename Attributes::score_t> || std::floating_point<typename Attributes::score_t>;
{ Attributes::ZERO } -> std::convertible_to<typename Attributes::score_t>;
{ Attributes::EPSILON } -> std::convertible_to<typename Attributes::score_t>;
};

template<typename score_type> struct StepwiseColorDefaultAttributes {
	using index_t = int;
	using score_t = score_type;

	static inline score_t constexpr ZERO = 0;
	static inline score_t constexpr EPSILON = [] { if constexpr (std::integral<score_t>) return 0; else return 1e-6; }();
};

template<STEPWISE_COLOR_ATTRIBUTES Attributes> class Color {
public:
	using score_t = Attributes::score_t;
	using index_t = Attributes::index_t;

	static inline bool constexpr IS_ROOTED = false;
	static inline score_t constexpr ZERO = Attributes::ZERO;
	static inline score_t constexpr EPSILON = Attributes::EPSILON;

	struct SharedConstData {
		using ParentClass = Color<Attributes>;

		struct Element {
			struct Node {
				unique_ptr<Node> lc, rc;
				index_t leafID = -1;
				score_t length = 0;

				bool isLeaf() const noexcept { return !lc; }
			};

			shared_ptr<Node> root;
		};

		vector<Element> elements;
		size_t nTaxa = 0;
		size_t multiplier = 1;

		size_t nElements() const noexcept { return elements.size(); }
	};

	struct Tree {
		struct Node {
			index_t parent = -1, lc = -1, rc = -1;
			index_t x = 0, y = 0, z = 0;
			score_t length = 0;
			score_t cox2 = 0, coy2 = 0, coz2 = 0, co1 = 0, co0 = 0;
		};

		struct QNode {
			index_t w = 0;
			score_t coxy = 0, coxz = 0, coyz = 0, cowx = 0, cowy = 0, cowz = 0;
			score_t cox = 0, coy = 0, coz = 0, cow = 0, co = 0;
		};

		vector<Node> nodes;
		vector<QNode> qnodes;
		vector<index_t> taxonID2nodeID; // taxonID2nodeID[iTaxon] -> iNode in nodes

		index_t build(typename SharedConstData::Element::Node const& sNode) noexcept {
			index_t lc = -1, rc = -1;
			if (!sNode.isLeaf()) {
				lc = build(*sNode.lc.get());
				rc = build(*sNode.rc.get());
			}
			index_t iNode = nodes.size();
			nodes.emplace_back();
			Node& node = nodes.back();
			node.length = sNode.length;
			node.lc = lc;
			node.rc = rc;
			if (lc == -1) {
				taxonID2nodeID[sNode.leafID] = iNode;
			}
			else {
				nodes[lc].parent = iNode;
				nodes[rc].parent = iNode;
			}
			return iNode;
		}

		Tree(typename SharedConstData::Element const& element, size_t nTaxa) noexcept : taxonID2nodeID(nTaxa, -1) {
			build(*element.root);
		}

		template<bool quadMode> void update(index_t iNode) noexcept {
			for (; iNode != -1; iNode = nodes[iNode].parent) {
				Node& w = nodes[iNode];
				Node& u = nodes[w.lc];
				Node& v = nodes[w.rc];

				w.x = u.x + v.x;
				w.y = u.y + v.y;
				w.z = u.z + v.z;

				score_t x = static_cast<score_t>(w.x);
				score_t y = static_cast<score_t>(w.y);
				score_t z = static_cast<score_t>(w.z);
				score_t L = w.length;
				score_t xyzl = x * y * z * L;

				w.cox2 = u.cox2 + v.cox2 + y * z * L;
				w.coy2 = u.coy2 + v.coy2 + x * z * L;
				w.coz2 = u.coz2 + v.coz2 + x * y * L;
				w.co1 = u.co1 + v.co1 - 2 * xyzl;
				w.co0 = u.co0 + v.co0 + (x + y + z + 3) * xyzl;

				if constexpr (quadMode) {
					QNode& W = qnodes[iNode];
					QNode& U = qnodes[w.lc];
					QNode& V = qnodes[w.rc];
					W.w = U.w + V.w;
					score_t wc = static_cast<score_t>(W.w);
					W.coxy = U.coxy + V.coxy + wc * z * L;
					W.coxz = U.coxz + V.coxz + wc * y * L;
					W.coyz = U.coyz + V.coyz + wc * x * L;
					W.cowx = U.cowx + V.cowx + y * z * L;
					W.cowy = U.cowy + V.cowy + x * z * L;
					W.cowz = U.cowz + V.cowz + x * y * L;
					W.cox = U.cox + V.cox - wc * y * z * L;
					W.coy = U.coy + V.coy - wc * x * z * L;
					W.coz = U.coz + V.coz - wc * x * y * L;
					W.cow = U.cow + V.cow - xyzl;
					W.co = U.co + V.co + 2 * wc * xyzl;
				}
			}
		}
	};

	void recursiveUpdate(size_t iElement, index_t iNode) noexcept {
		Tree& tree = trees[iElement];
		if ((quadMode || !tree.qnodes.empty()) && tree.qnodes.size() == tree.nodes.size()) tree.template update<true>(iNode);
		else tree.template update<false>(iNode);
		typename Tree::Node const& r = tree.nodes.back();
		score_t rx = static_cast<score_t>(r.x);
		score_t ry = static_cast<score_t>(r.y);
		score_t rz = static_cast<score_t>(r.z);
		scores[iElement] = (rx * (rx - 1) * r.cox2 + ry * (ry - 1) * r.coy2 + rz * (rz - 1) * r.coz2 + (rx + ry + rz) * r.co1 + r.co0) / 2;
	}

	vector<Tree> trees;
	vector<score_t> scores;
	bool quadMode = false;

public:
	Color(SharedConstData const& data) noexcept : scores(data.nElements()) {
		trees.reserve(data.nElements());
		for (auto const& element : data.elements) {
			trees.emplace_back(element, data.nTaxa);
		}
	}

	void elementSetTaxonColor(size_t iElement, size_t iTaxon, size_t iColor) noexcept {
		Tree& tree = trees[iElement];
		index_t iNode = tree.taxonID2nodeID[iTaxon];
		if (iNode == -1) return;
		typename Tree::Node& node = tree.nodes[iNode];
		// Assuming x2a, xya or alike are all zeros
		if (iColor == 0) node.x++;
		if (iColor == 1) node.y++;
		if (iColor == 2) node.z++;
		if (iColor == 3) {
			if (tree.qnodes.empty()) tree.qnodes.resize(tree.nodes.size());
			tree.qnodes[iNode].w++;
		}
		recursiveUpdate(iElement, node.parent);
	}

	void elementClearTaxonColor(size_t iElement, size_t iTaxon, size_t iColor) noexcept {
		Tree& tree = trees[iElement];
		index_t iNode = tree.taxonID2nodeID[iTaxon];
		if (iNode == -1) return;
		typename Tree::Node& node = tree.nodes[iNode];
		// Assuming x2a, xya or alike are all zeros
		if (iColor == 0) node.x--;
		if (iColor == 1) node.y--;
		if (iColor == 2) node.z--;
		if (iColor == 3) {
			if (tree.qnodes.empty()) tree.qnodes.resize(tree.nodes.size());
			tree.qnodes[iNode].w--;
		}
		recursiveUpdate(iElement, node.parent);
	}

	void elementClearAndSetTaxonColor(size_t iElement, size_t iTaxon, size_t iColor, size_t jColor) noexcept {
		Tree& tree = trees[iElement];
		index_t iNode = tree.taxonID2nodeID[iTaxon];
		if (iNode == -1) return;
		typename Tree::Node& node = tree.nodes[iNode];
		// Assuming x2a, xya or alike are all zeros
		if (iColor == 0) node.x--;
		if (iColor == 1) node.y--;
		if (iColor == 2) node.z--;
		if (iColor == 3) {
			if (tree.qnodes.empty()) tree.qnodes.resize(tree.nodes.size());
			tree.qnodes[iNode].w--;
		}
		if (jColor == 0) node.x++;
		if (jColor == 1) node.y++;
		if (jColor == 2) node.z++;
		if (jColor == 3) {
			if (tree.qnodes.empty()) tree.qnodes.resize(tree.nodes.size());
			tree.qnodes[iNode].w++;
		}
		recursiveUpdate(iElement, node.parent);
	}

	score_t elementScore(size_t iElement) const noexcept { return scores[iElement]; }

		
	array<score_t, 3> elementQuadripartitionScores(size_t iElement) const noexcept {
		if (trees[iElement].qnodes.empty()) return { ZERO, ZERO, ZERO };
		typename Tree::Node const& r = trees[iElement].nodes.back();
		typename Tree::QNode const& R = trees[iElement].qnodes.back();
		score_t x = static_cast<score_t>(r.x);
		score_t y = static_cast<score_t>(r.y);
		score_t z = static_cast<score_t>(r.z);
		score_t w = static_cast<score_t>(R.w);
		score_t shared = w * R.cow + x * R.cox + y * R.coy + z * R.coz + R.co;
		return { R.coxy * x * y + R.cowz * w * z + shared, R.coxz * x * z + R.cowy * w * y + shared, R.cowx * w * x + R.coyz * y * z + shared };
	}

	void setQuadripartitionMode(bool mode) noexcept {
		if (quadMode == mode) return;
		quadMode = mode;
		if (mode) {
			for (Tree& tree : trees) tree.qnodes.assign(tree.nodes.size(), typename Tree::QNode{});
		}
		else {
			for (Tree& tree : trees) vector<typename Tree::QNode>().swap(tree.qnodes);
		}
	}
		
};

namespace DriverHelper {

	using namespace std;

	namespace Newick {
		void skipWhitespace(string_view& sv) noexcept { while (!sv.empty() && isspace(static_cast<unsigned char>(sv.front()))) sv.remove_prefix(1); }

		pair<string, string> splitLabelAndLength(string_view& sv) noexcept {
			skipWhitespace(sv);
			size_t i = 0;
			while (i < sv.size() && sv[i] != ':' && sv[i] != ',' && sv[i] != ')' && sv[i] != ';') i++;
			string label = string(sv.substr(0, i));
			sv.remove_prefix(i);
			string length;
			if (!sv.empty() && sv[0] == ':') {
				sv.remove_prefix(1);
				skipWhitespace(sv);
				i = 0;
				while (i < sv.size() && sv[i] != ',' && sv[i] != ')' && sv[i] != ';') i++;
				length = string(sv.substr(0, i));
				sv.remove_prefix(i);
			}
			return { label, length };
		}

		optional<double> parseLength(string const& s) noexcept {
			try {
				return std::stod(s);
			}
			catch (...) {
				return std::nullopt;
			}
		}
	}

	struct Node {
		vector<shared_ptr<Node> > children;
		string label, length;
		bool isReal = true;

		Node(string_view& sv) { // Assuming the input is a valid Newick format
			Newick::skipWhitespace(sv);
			if (sv.empty()) throw std::invalid_argument("Empty Newick tree");
			if (sv[0] == '(') {
				sv.remove_prefix(1);
				while (true) {
					children.emplace_back(make_shared<Node>(sv));
					Newick::skipWhitespace(sv);
					if (!sv.empty() && sv[0] == ',') {
						sv.remove_prefix(1);
						continue;
					}
					else if (!sv.empty() && sv[0] == ')') {
						sv.remove_prefix(1);
						break;
					}
					else throw std::invalid_argument("Invalid Newick format");
				}
			}
			tie(label, length) = Newick::splitLabelAndLength(sv);
		}

		Node(shared_ptr<Node> lc, shared_ptr<Node> rc, bool isReal) : isReal(isReal) {
			children.push_back(lc);
			children.push_back(rc);
		}

		int huffman() noexcept {
			if (children.empty()) {
				common::taxonName2ID[label];
				return 1;
			}
			if (children.size() == 1) {
				common::LogInfo errlog(-99);
				errlog.log() << "Error: Invalid Newick format: Node with only one child found!" << std::endl;
				exit(-1);
			}
			auto cmp = [](pair<shared_ptr<Node>, int> const& left, pair<shared_ptr<Node>, int> const& right) { return left.second < right.second; };
			priority_queue<pair<shared_ptr<Node>, int>, vector<pair<shared_ptr<Node>, int> >, decltype(cmp)> pq(cmp);
			for (auto& child : children) pq.push({ child, child->huffman() });
			children.clear();
			while (pq.size() > 2) {
				auto [lc, hlc] = pq.top(); pq.pop();
				auto [rc, hrc] = pq.top(); pq.pop();
				pq.push({ make_shared<Node>(lc, rc, false), hlc + hrc });
			}
			{
				auto [lc, hlc] = pq.top(); pq.pop();
				auto [rc, hrc] = pq.top(); pq.pop();
				children.push_back(lc);
				children.push_back(rc);
				return hlc + hrc;
			}
		}

		template<typename Color> Color::SharedConstData::Element::Node* convert(size_t multiplier) noexcept {
			using DataNode = typename Color::SharedConstData::Element::Node;
			DataNode* node = new DataNode();

			if (!children.empty()) {
				node->lc.reset(children[0]->convert<Color>(multiplier));
				node->rc.reset(children[1]->convert<Color>(multiplier));
			}
			else {
				node->leafID = common::taxonName2ID[label];
			}

			optional<double> len = Newick::parseLength(length);
			if (len) node->length = *len * multiplier;
			else node->length = 0;
			return node;
		}
	};

	template<typename DataClass> DataClass read() {
		size_t multiplier = 1;
		if constexpr (std::integral<typename DataClass::ParentClass::score_t>) {
			size_t precision = ARG.get<size_t>("precision");
			multiplier = std::pow(10, precision);
		}

		DataClass data;
		data.multiplier = multiplier;
		ifstream fin(ARG.get<string>("input"));
		if (!fin.is_open()) {
			common::LogInfo errlog(-99);
			errlog.log() << "Error: Unable to open input file: " << ARG.get<string>("input") << std::endl;
			exit(-1);
		}
		string line;
		vector<shared_ptr<Node> > trees;
		while (getline(fin, line)) {
			string_view sv(line);
			Newick::skipWhitespace(sv);
			if (sv.empty() || sv.front() == ';') continue;
			shared_ptr<Node> root(new Node(sv));
			root->huffman();
			trees.push_back(root);
		}
		if (trees.empty()) {
			common::LogInfo errlog(-99);
			errlog.log() << "Error: No valid Newick trees found in input file: " << ARG.get<string>("input") << std::endl;
			exit(-1);
		}
		data.nTaxa = common::taxonName2ID.nTaxa();
		data.elements.reserve(trees.size());
		for (auto& tree : trees) {
			data.elements.emplace_back();
			data.elements.back().root.reset(tree->convert<typename DataClass::ParentClass>(multiplier));
			tree.reset();
		}
		return data;
	}

};

template<bool> class Driver : public common::LogInfo
{
	using string = std::string;

public:
#ifdef __STRICT_ANSI__
	using DataClasses = std::variant<typename Color<StepwiseColorDefaultAttributes<double> >::SharedConstData, typename Color<StepwiseColorDefaultAttributes<long double> >::SharedConstData, typename Color<StepwiseColorDefaultAttributes<long long> >::SharedConstData>;
#else
	using DataClasses = std::variant<typename Color<StepwiseColorDefaultAttributes<double> >::SharedConstData, typename Color<StepwiseColorDefaultAttributes<long double> >::SharedConstData, typename Color<StepwiseColorDefaultAttributes<long long> >::SharedConstData, typename Color<StepwiseColorDefaultAttributes<__int128> >::SharedConstData>;
#endif

	using BranchAnnotations = branch_annotation::BranchAnnotations<quadripartition_support::BA_QS, quadripartition_support::BA_LBB, quadripartition_support_spr44::BA_SBB, quadripartition_support::BA_CU_CASTER>;

	static std::string constexpr DEFAULT_SUPPORT_ANNOTATION() noexcept { return "sbb"; };
	static std::string constexpr DEFAULT_LENGTH_ANNOTATION() noexcept { return "cu"; };

	static std::pair<string, string> programNames() noexcept {
		return { "astral-iad", "Accurate Species Tree ALgorithm -- InterAnchor Distance (ASTRAL-IAD)" };
	}

	static void addArguments() noexcept {
#ifdef __STRICT_ANSI__
		ARG.addArgument('\0', "datatype", "integer", "1. double (float64) 2. long double (compiler dependent) 3. long long (int64)", 0, true, true, "1");
#else
		ARG.addArgument('\0', "datatype", "integer", "1. double (float64) 2. long double (compiler dependent) 3. long long (int64) 4. __int128 (int128)", 0, true, true, "1");
#endif
		ARG.addArgument('\0', "precision", "integer", "Precision for rounding in digits (integer mode only)", 0, true, true, "5");
	}

	static DataClasses getStepwiseColorSharedConstData() noexcept {
		size_t datatype = ARG.get<size_t>("datatype");
		if (datatype == 1) return DriverHelper::read<typename Color<StepwiseColorDefaultAttributes<double> >::SharedConstData>();
		if (datatype == 2) return DriverHelper::read<typename Color<StepwiseColorDefaultAttributes<long double> >::SharedConstData>();
		if (datatype == 3) {
			auto d = DriverHelper::read<typename Color<StepwiseColorDefaultAttributes<long long> >::SharedConstData>();
			double const maxQuartetScale = 2.0 * std::pow(static_cast<double>(d.nTaxa), 4) * static_cast<double>(d.multiplier) * static_cast<double>(std::max<size_t>(1, d.nTaxa));
			if (maxQuartetScale > 4.0e18) {
				common::LogInfo vlog(-99);
				vlog.log() << "Warning: --datatype 3 (int64) with nTaxa=" << d.nTaxa << " and multiplier=" << d.multiplier
					<< " risks signed 64-bit integer overflow in quartet distance terms; prefer --datatype 1 (double) or --datatype 4 (__int128)." << std::endl;
			}
			return d;
		}
#ifndef __STRICT_ANSI__
		if (datatype == 4) return DriverHelper::read<typename Color<StepwiseColorDefaultAttributes<__int128> >::SharedConstData>();
#endif

		common::LogInfo vlog(-99);
		vlog.log() << "Error: Invalid datatype: " << datatype << std::endl;
		exit(-1);
	}
};

class Documentation : public common::DocumentationBase {
protected:
	string introduction() const noexcept override {
		return R"YOHANETYO(# Accurate Species Tree ALgorithm -- InterAnchor Distance (ASTRAL-IAD)

)YOHANETYO";
	}

	string input() const noexcept override {
		return R"YOHANETYO(# INPUT

)YOHANETYO";
	}

	string programName() const noexcept override { return "astral-iad"; }

	string exampleInput() const noexcept override { return "genetree.nw"; }
};

};
#endif // !ASTRAL_IAD_HPP
