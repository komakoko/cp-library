#ifndef GENERAL_MATCHING_HPP
#define GENERAL_MATCHING_HPP

#include "../components/incremental_tree_union.hpp"
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

class GeneralMatching {
	using Edge = std::pair<int, int>;
	int n, cardinality = 0;
	bool solved = true;
	std::vector<Edge> input;

	struct Search {
		int n;
		std::vector<int> start, to, mate, label, base, seen, queue;
		std::vector<std::int64_t> potential;
		std::vector<Edge> bridge, contractions;
		std::vector<int> bucket, next, source, member, sibling;
		int clock = 0, stamp = 0;

		Search(int count, const std::vector<Edge> &edges, const std::vector<int> &id,
			const std::vector<int> &vertex, const std::vector<int> &initial)
			: n(count), start(static_cast<std::size_t>(n) + 2), to(edges.size() * 2),
			mate(n + 1) {
			for (auto [u, v] : edges) ++start[id[u] + 1], ++start[id[v] + 1];
			std::partial_sum(start.begin(), start.end(), start.begin());
			auto cursor = start;
			for (auto [u, v] : edges) {
				int a = id[u], b = id[v];
				to[cursor[a]++] = b;
				to[cursor[b]++] = a;
			}
			for (int v = 1; v <= n; ++v) {
				int w = initial[vertex[v - 1]];
				if (w >= 0) mate[v] = id[w];
			}
		}
		void contract(matching_detail::IncrementalTreeUnion &tree, int x, int y) {
			int a = tree.find(x), b = tree.find(y);
			int u = a, v = b;
			++stamp;
			seen[u] = seen[v] = stamp;
			for (;;) {
				if (mate[v]) std::swap(u, v);
				u = tree.find(bridge[u].first);
				if (seen[u] == stamp) break;
				seen[u] = stamp;
			}
			for (int w : {a, b}) while (w != u) {
				int inner = mate[w], above = tree.find(bridge[w].first);
				bridge[inner] = {x, y};
				label[inner] = label[x];
				potential[inner] = 2LL * clock + 1 - potential[inner];
				queue.push_back(inner);
				tree.link(w);
				tree.link(inner);
				contractions.emplace_back(w, u);
				contractions.emplace_back(inner, u);
				w = above;
			}
		}
		bool distances() {
			matching_detail::IncrementalTreeUnion tree(n);
			std::fill(label.begin(), label.end(), 0);
			std::fill(seen.begin(), seen.end(), 0);
			std::fill(potential.begin(), potential.end(), 1);
			std::fill(bucket.begin(), bucket.end(), -1);
			queue.clear();
			contractions.clear();
			stamp = 0;
			for (int v = 1; v <= n; ++v) if (!mate[v] && start[v] != start[v + 1]) {
				tree.grow(0, v);
				label[v] = v;
				queue.push_back(v);
			}
			auto grow = [&](int x, int y) {
				int z = mate[y];
				tree.grow(x, y);
				tree.grow(y, z);
				label[y] = -1;
				label[z] = label[x];
				potential[y] = clock;
				potential[z] = clock + 1;
				bridge[z] = {x, y};
				queue.push_back(z);
			};
			int shortest = n / 2 + 1;
			std::size_t head = 0, keep = 0;
			for (clock = 0; clock <= n / 2; ++clock) {
				keep = contractions.size();
				if (clock == shortest) break;
				for (int e = bucket[clock]; e >= 0; e = next[e]) {
					int y = to[e], x = source[e];
					if (!label[y]) grow(x, y);
					else if (label[y] > 0 && potential[x] + potential[y] == 2LL * clock) {
						if (label[x] != label[y]) { shortest = clock; break; }
						if (tree.find(x) != tree.find(y)) contract(tree, x, y);
					}
				}
				while (clock < shortest && head < queue.size()) {
					int x = queue[head++];
					for (int e = start[x]; e < start[x + 1]; ++e) {
						int y = to[e];
						if (label[y] < 0) continue;
						auto t = label[y] ? (potential[x] + potential[y]) / 2 : potential[x] + 1;
						if (label[y] && label[y] != label[x]) {
							if (t < shortest) shortest = static_cast<int>(t);
							if (clock == shortest) break;
						} else if (!label[y] || tree.find(x) != tree.find(y)) {
							if (t == clock) {
								if (label[y]) contract(tree, x, y);
								else grow(x, y);
							} else if (t <= n / 2) {
								source[e] = x;
								next[e] = bucket[t];
								bucket[t] = e;
							}
						}
					}
				}
				if (clock == shortest) break;
			}
			if (clock > n / 2) return false;
			for (int v = 1; v <= n; ++v) {
				if (label[v] > 0) potential[v] -= clock;
				if (label[v] < 0) potential[v] = 1 + clock - potential[v];
			}
			std::iota(base.begin(), base.end(), 0);
			while (keep) {
				auto [v, b] = contractions[--keep];
				base[v] = base[b];
			}
			return true;
		}
		int augment() {
			matching_detail::IncrementalTreeUnion tree(n);
			auto find = [&](int v) { return tree.find(base[v]); };
			std::fill(label.begin(), label.end(), 0);
			std::fill(member.begin(), member.end(), 0);
			for (int v = 1; v <= n; ++v) {
				sibling[v] = member[base[v]];
				member[base[v]] = v;
			}
			std::vector<Edge> flips;
			auto flip = [&](int x, int y) {
				flips = {{y, x}, {x, y}};
				while (!flips.empty()) {
					auto [v, w] = flips.back();
					flips.pop_back();
					int t = mate[v];
					mate[v] = w;
					if (mate[t] != v) continue;
					auto [a, b] = bridge[v];
					if (find(b) == b) {
						mate[t] = a;
						flips.emplace_back(a, t);
					} else {
						flips.emplace_back(b, a);
						flips.emplace_back(a, b);
					}
				}
			};
			struct Frame { int vertex, outer, edge; };
			std::vector<Frame> stack;
			auto scan = [&](int b, int outer) {
				int v = member[b];
				stack.push_back({v, outer, start[v]});
			};
			int paths = 0, order = 0;
			for (int root = 1; root <= n; ++root) if (!mate[root] && start[root] != start[root + 1] && !label[base[root]]) {
				int r = base[root];
				tree.grow(0, r);
				label[r] = ++order;
				scan(r, r);
				while (!stack.empty()) {
					auto &[x, bx, edge] = stack.back();
					if (edge == start[x + 1]) {
						x = sibling[x];
						if (x) edge = start[x];
						else stack.pop_back();
						continue;
					}
					int y = to[edge++];
					if (potential[x] + potential[y] != 0) continue;
					int by = find(y);
					if (!label[by]) {
						label[by] = -1;
						if (!mate[by]) {
							flip(x, y);
							++paths;
							stack.clear();
							continue;
						}
						int bz = find(mate[by]);
						tree.grow(bx, by);
						tree.grow(by, bz);
						bridge[bz] = {x, y};
						label[bz] = ++order;
						scan(bz, bz);
					} else if (label[bx] < label[by]) {
						int outer = bx, from = x;
						while (by != outer) {
							int inner = find(mate[by]), above = find(bridge[by].first);
							bridge[inner] = {from, y};
							tree.link(by);
							tree.link(inner);
							scan(inner, outer);
							by = above;
						}
					}
				}
			}
			assert(paths > 0);
			return paths;
		}
		int peel() {
			std::vector<int> degree(n + 1);
			queue.clear();
			for (int v = 1; v <= n; ++v) {
				degree[v] = start[v + 1] - start[v];
				if (degree[v] == 1) queue.push_back(v);
			}
			if (queue.empty()) return 0;
			std::vector<int> fixed(n + 1);
			int pairs = 0;
			for (std::size_t i = 0; i < queue.size(); ++i) {
				int u = queue[i];
				if (degree[u] != 1) continue;
				int e = start[u];
				while (fixed[to[e]]) ++e;
				int v = to[e];
				fixed[u] = v;
				fixed[v] = u;
				degree[u] = degree[v] = 0;
				for (int j = start[v]; j < start[v + 1]; ++j) {
					int w = to[j];
					if (!fixed[w] && --degree[w] == 1) queue.push_back(w);
				}
				++pairs;
			}
			int end = 0;
			for (int v = 1; v <= n; ++v) {
				int begin = start[v];
				start[v] = end;
				if (fixed[v]) mate[v] = fixed[v];
				else {
					if (fixed[mate[v]]) mate[v] = 0;
					for (int e = begin; e < start[v + 1]; ++e) if (!fixed[to[e]]) to[end++] = to[e];
				}
			}
			start[n + 1] = end;
			return pairs;
		}
		int solve(int count) {
			int forced = peel(), active = n;
			if (forced) {
				count = forced;
				active = 0;
				for (int v = 1; v <= n; ++v) if (start[v] != start[v + 1]) {
					++active;
					if (!mate[v]) {
						for (int e = start[v]; e < start[v + 1]; ++e) if (!mate[to[e]]) {
							mate[v] = to[e];
							mate[to[e]] = v;
							break;
						}
					}
				}
				for (int v = 1; v <= n; ++v) if (start[v] != start[v + 1] && v < mate[v]) ++count;
			}
			int bound = forced + active / 2;
			if (count == bound) return count;
			label.resize(n + 1);
			base.resize(n + 1);
			seen.resize(n + 1);
			potential.resize(n + 1);
			bridge.resize(n + 1);
			member.resize(n + 1);
			sibling.resize(n + 1);
			bucket.resize(n / 2 + 1);
			next.resize(start[n + 1]);
			source.resize(start[n + 1]);
			while (count < bound && distances()) count += augment();
			return count;
		}
	};
public:
	std::vector<int> mate;
	explicit GeneralMatching(int n) : n(n), mate(n, -1) { assert(n >= 0); }
	int size() const { return n; }
	void reserve(std::size_t m) { input.reserve(m); }
	void add_edge(int u, int v) {
		assert(0 <= u && u < n && 0 <= v && v < n);
		if (u == v || cardinality == n / 2) return;
		input.emplace_back(u, v);
		solved = false;
		if (mate[u] == -1 && mate[v] == -1) {
			mate[u] = v;
			mate[v] = u;
			++cardinality;
		}
	}
	int build() {
		if (solved || cardinality == n / 2) return cardinality;
		std::vector<int> id(n), vertex;
		for (auto [u, v] : input) for (int x : {u, v}) if (!id[x]) {
			vertex.push_back(x);
			id[x] = static_cast<int>(vertex.size());
		}
		if (cardinality < static_cast<int>(vertex.size()) / 2) {
			Search search(static_cast<int>(vertex.size()), input, id, vertex, mate);
			cardinality = search.solve(cardinality);
			for (int x : vertex) mate[x] = search.mate[id[x]] ? vertex[search.mate[id[x]] - 1] : -1;
		}
		solved = true;
		return cardinality;
	}
	int matching_size() { return build(); }
	std::vector<std::pair<int, int>> maximum_matching() { build(); return edges(); }
	std::vector<std::pair<int, int>> edges() const {
		std::vector<std::pair<int, int>> result;
		result.reserve(cardinality);
		for (int u = 0; u < n; ++u) if (u < mate[u]) result.emplace_back(u, mate[u]);
		return result;
	}
};

#endif
