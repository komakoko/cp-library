#ifndef CHINESE_POSTMAN_DETAIL_HPP
#define CHINESE_POSTMAN_DETAIL_HPP

#include "../graph/eulerian_trail.hpp"
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace chinese_postman_detail {
using Weight = std::int64_t;
using Cost = __int128_t;

struct Result { Cost cost; std::vector<int> multiplicity; };
struct Tour { Cost cost; std::vector<int> vertices, edges; };

struct Graph {
	struct Edge { int from, to; Weight weight; };
	static constexpr int edge_limit = std::numeric_limits<int>::max() / 2;
	int n;
	std::vector<Edge> edges;

	explicit Graph(int n) : n(n) { assert(0 <= n && n <= std::numeric_limits<int>::max() - 2); }
	int add_edge(int u, int v, Weight w) {
		assert(0 <= u && u < n && 0 <= v && v < n && w >= 0);
		assert(edges.size() < std::size_t(edge_limit));
		int id = int(edges.size());
		edges.push_back({u, v, w});
		return id;
	}
	std::vector<std::pair<int, int>> endpoints() const {
		std::vector<std::pair<int, int>> ends;
		ends.reserve(edges.size());
		for (auto [u, v, w] : edges) ends.emplace_back(u, v);
		return ends;
	}
	Result base_result() const {
		Result result{0, std::vector<int>(edges.size(), 1)};
		for (const auto &e : edges) result.cost += e.weight;
		return result;
	}
	template<bool Directed>
	std::optional<Tour> tour(const Result &result, int start) const {
		if (start >= 0 && !edges.empty() && std::none_of(edges.begin(), edges.end(),
			[&](const Edge &e) { return e.from == start || e.to == start; })) return std::nullopt;
		std::int64_t length = 0;
		for (int count : result.multiplicity) length += count;
		if (length > edge_limit) throw std::length_error("Chinese Postman tour is too long");
		EulerianTrail<Directed> graph(n);
		graph.reserve(length);
		std::vector<int> original;
		original.reserve(length);
		for (int id = 0; id < int(edges.size()); ++id) {
			const auto &e = edges[id];
			for (int i = 0; i < result.multiplicity[id]; ++i) {
				graph.add_edge(e.from, e.to);
				original.push_back(id);
			}
		}
		auto path = graph.solve(start);
		assert(path);
		for (int &id : path->edges) id = original[id];
		return Tour{result.cost, std::move(path->vertices), std::move(path->edges)};
	}
};
}

#endif
