#ifndef NEWICK_HPP
#define NEWICK_HPP

#include <cstddef>
#include <exception>
#include <stdexcept>

#include "common.hpp"
#include "ai_boundary.hpp"

namespace newick {

	namespace ai_maintained {

		using UserInputError = ::ai_maintained::UserInputError;

		// AI-maintained implementation of Newick parsing.
		// External file / user data problems are reported via ai_maintained::UserInputError
		// and converted by ai_boundary::invoke in the delegating wrapper.
		class Newick {
		public:
			struct Node {
				std::string name;
				std::vector<Node*> children;
				Node* lc = nullptr;
				Node* rc = nullptr;

				bool isLeaf() const noexcept { return children.empty() && !lc; }
			};

		private:
			std::vector<std::unique_ptr<Node> > nodes_;
			Node* root_ = nullptr;
			bool resolved_ = false;

			static bool isSpace(char c) noexcept {
				return c == ' ' || c == '\t' || c == '\n' || c == '\r';
			}

			Node* newNode() {
				nodes_.push_back(std::unique_ptr<Node>(new Node()));
				return nodes_.back().get();
			}

			static std::string readName(std::string const& s, std::size_t& i) {
				std::string name;
				if (i < s.size() && (s[i] == '\'' || s[i] == '"')) {
					char const quote = s[i++];
					while (i < s.size() && s[i] != quote) name += s[i++];
					if (i < s.size()) ++i;
				}
				else {
					while (i < s.size()) {
						char const c = s[i];
						if (c == ';' || c == ')' || c == ',' || c == '(' ||
							c == ':' || c == '[' || isSpace(c)) break;
						name += c;
						++i;
					}
				}
				while (i < s.size() && isSpace(s[i])) ++i;
				return name;
			}

			static void skipTrailing(std::string const& s, std::size_t& i) {
				for (;;) {
					if (i < s.size() && s[i] == ':') {
						++i;
						while (i < s.size() && s[i] != ',' && s[i] != ')' &&
							s[i] != ';' && s[i] != '[') ++i;
					}
					else if (i < s.size() && s[i] == '[') {
						int depth = 0;
						while (i < s.size()) {
							if (s[i] == '[') ++depth;
							else if (s[i] == ']') { --depth; if (depth == 0) { ++i; break; } }
							++i;
						}
					}
					else if (i < s.size() && isSpace(s[i])) ++i;
					else break;
				}
			}

			Node* parseSubtree(std::string const& s, std::size_t& i) {
				while (i < s.size() && isSpace(s[i])) ++i;
				Node* const node = newNode();
				if (i < s.size() && s[i] == '(') {
					++i;
					for (;;) {
						node->children.push_back(parseSubtree(s, i));
						while (i < s.size() && isSpace(s[i])) ++i;
						if (i < s.size() && s[i] == ',') { ++i; continue; }
						break;
					}
					if (i < s.size() && s[i] == ')') ++i;
					else throw UserInputError("Newick: unbalanced parentheses");
					node->name = readName(s, i);
					skipTrailing(s, i);
				}
				else {
					node->name = readName(s, i);
					skipTrailing(s, i);
				}
				return node;
			}

			Node* buildBalanced(std::vector<Node*> const& kids, std::size_t a, std::size_t b) {
				if (b - a == 1) return kids[a];
				std::size_t const h = a + (b - a) / 2;
				Node* const n = newNode();
				n->lc = buildBalanced(kids, a, h);
				n->rc = buildBalanced(kids, h, b);
				return n;
			}

			void resolveNode(Node* n) {
				if (n->children.empty()) return;
				for (Node* const c : n->children) resolveNode(c);
				std::vector<Node*> const kids = std::move(n->children);
				n->children.clear();
				if (kids.size() == 1) {
					throw UserInputError("Newick: unary node is not supported");
				}
				if (kids.size() == 2) {
					n->lc = kids[0];
					n->rc = kids[1];
				}
				else {
					Node* const r = buildBalanced(kids, 0, kids.size());
					n->lc = r->lc;
					n->rc = r->rc;
				}
			}

			void assignImpl(std::string const& text) {
				root_ = nullptr;
				nodes_.clear();
				resolved_ = false;
				std::size_t i = 0;
				if (text.empty()) return;
				root_ = parseSubtree(text, i);
			}

		public:
			Newick() noexcept = default;

			explicit Newick(std::string const& text) {
				assignImpl(text);
			}

			void assign(std::string const& text) {
				assignImpl(text);
			}

			static std::vector<Newick> readFile(std::string const& path) {
				std::ifstream fin(path);
				if (!fin.is_open()) {
					throw UserInputError("Newick: unable to open file: " + path);
				}
				std::string content((std::istreambuf_iterator<char>(fin)), std::istreambuf_iterator<char>());
				std::vector<Newick> trees;
				std::size_t pos = 0;
				while (pos < content.size()) {
					while (pos < content.size() && (isSpace(content[pos]) || content[pos] == ';')) ++pos;
					if (pos >= content.size()) break;
					std::size_t start = pos;
					int quote = 0;
					int commentDepth = 0;
					while (pos < content.size()) {
						char const c = content[pos];
						if (quote != 0) {
							if (c == quote) quote = 0;
						}
						else if (commentDepth > 0) {
							if (c == '[') ++commentDepth;
							else if (c == ']') --commentDepth;
						}
						else {
							if (c == '\'' || c == '"') quote = c;
							else if (c == '[') commentDepth = 1;
							else if (c == ';') { ++pos; break; }
						}
						++pos;
					}
					std::string treeText = content.substr(start, pos - start);
					if (treeText.find_first_not_of(" \t\r\n;") == std::string::npos) continue;
					trees.push_back(Newick(treeText));
					trees.back().arbitrarilyResolve();
				}
				return trees;
			}

			bool empty() const noexcept { return !root_; }
			Node* root() const noexcept { return root_; }
			bool resolved() const noexcept { return resolved_; }

			void arbitrarilyResolve() {
				if (!root_) return;
				resolveNode(root_);
				resolved_ = true;
			}

			std::size_t nLeaves() const noexcept {
				std::size_t n = 0;
				std::vector<Node const*> stack;
				if (root_) stack.push_back(root_);
				while (!stack.empty()) {
					Node const* const cur = stack.back();
					stack.pop_back();
					if (cur->isLeaf()) ++n;
					else {
						if (cur->lc) stack.push_back(cur->lc);
						if (cur->rc) stack.push_back(cur->rc);
						for (Node* const c : cur->children) stack.push_back(c);
					}
				}
				return n;
			}
		};

	} // namespace ai_maintained

	ChangeLog logNewick("Newick",
		"2026-10-15", "Chao Zhang", "AI generated Newick parser, printing error messages when throwing exceptions", "patch",
		"2026-12-30", "Chao Zhang", "Read multi-line and multi-tree Newick files by splitting on top-level semicolons", "patch",
		"2026-12-31", "Chao Zhang", "Split Newick parser into a delegating wrapper and ai_maintained implementation", "patch");

	// Human-owned delegating facade. Contains no parsing logic: every call is forwarded
	// to ai_maintained::Newick through ai_boundary::invoke, which turns ai_maintained
	// exceptions (UserInputError / CallerInputError / ContractError) into diagnostics
	// and exit codes.
	class Newick {
		ai_maintained::Newick impl;

		static ai_maintained::Newick makeImpl(std::string const& text) {
			return ai_boundary::invoke("Newick::Newick", [&] {
				return ai_maintained::Newick(text);
			}, ai_boundary::NoopHook{}, ai_boundary::NoopHook{});
		}

	public:
		using Node = ai_maintained::Newick::Node;

		Newick() noexcept = default;

		explicit Newick(std::string const& text)
			: impl(makeImpl(text)) {}

		void assign(std::string const& text) {
			ai_boundary::invoke("Newick::assign", [&] { impl.assign(text); });
		}

		static std::vector<Newick> readFile(std::string const& path) {
			return ai_boundary::invoke("Newick::readFile", [&] {
				std::vector<ai_maintained::Newick> impls = ai_maintained::Newick::readFile(path);
				std::vector<Newick> trees;
				trees.reserve(impls.size());
				for (auto& tree : impls) {
					Newick out;
					out.impl = std::move(tree);
					trees.push_back(std::move(out));
				}
				return trees;
			}, ai_boundary::NoopHook{}, ai_boundary::NoopHook{}, path);
		}

		bool empty() const noexcept { return impl.empty(); }
		Node* root() const noexcept { return impl.root(); }
		bool resolved() const noexcept { return impl.resolved(); }

		void arbitrarilyResolve() {
			ai_boundary::invoke("Newick::arbitrarilyResolve", [&] { impl.arbitrarilyResolve(); });
		}

		std::size_t nLeaves() const noexcept { return impl.nLeaves(); }
	};

	namespace detail {

		inline common::AnnotatedBinaryTree::BinaryCladogram* buildCladogram(
			Newick::Node const* const src,
			std::vector<std::unique_ptr<common::AnnotatedBinaryTree::BinaryCladogram> >& arena) {
			arena.push_back(std::make_unique<common::AnnotatedBinaryTree::BinaryCladogram>());
			common::AnnotatedBinaryTree::BinaryCladogram* const clado = arena.back().get();
			if (src->lc == nullptr) {
				clado->name = src->name;
			}
			else {
				clado->lc = buildCladogram(src->lc, arena);
				clado->rc = buildCladogram(src->rc, arena);
			}
			return clado;
		}

	}

	inline std::vector<common::AnnotatedBinaryTree> readGuideTrees(std::string const& path) {
		std::vector<common::AnnotatedBinaryTree> trees;
		if (path.empty()) return trees;
		std::vector<Newick> const newicks = Newick::readFile(path);
		trees.reserve(newicks.size());
		std::vector<std::unique_ptr<common::AnnotatedBinaryTree::BinaryCladogram> > arena;
		for (Newick const& nwk : newicks) {
			arena.clear();
			trees.emplace_back(*detail::buildCladogram(nwk.root(), arena));
		}
		return trees;
	}

}

#endif // !NEWICK_HPP
