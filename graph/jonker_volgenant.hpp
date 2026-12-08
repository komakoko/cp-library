#ifndef JONKER_VOLGENANT_HPP
#define JONKER_VOLGENANT_HPP

#include "../components/dense_assignment.hpp"
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

template<class Cost = __int128_t>
struct JonkerVolgenant {
	static_assert(std::numeric_limits<Cost>::is_integer && std::numeric_limits<Cost>::is_signed && sizeof(Cost) <= 16);
	Cost cost = 0;
	std::vector<int> row_to_col, col_to_row;

	template<class Matrix>
	explicit JonkerVolgenant(const Matrix &a) {
		assert(std::size_t(a.size()) <= std::size_t(std::numeric_limits<int>::max()));
		int n = int(a.size());
		using T = std::remove_cvref_t<decltype(a[0][0])>;
		std::vector<const T *> rows(n);
		for (int i = 0; i < n; ++i) {
			assert(std::size_t(a[i].size()) == std::size_t(n));
			rows[i] = std::data(a[i]);
		}
		solve(n, rows);
	}
	template<class T>
	JonkerVolgenant(int n, const T *a, int stride = -1) {
		assert(n >= 0);
		if (stride == -1) stride = n;
		assert(stride >= n);
		std::vector<const T *> rows(n);
		for (int i = 0; i < n; ++i) rows[i] = a + std::size_t(i) * stride;
		solve(n, rows);
	}

  private:
	template<class Work, class Value>
	void augmenting_row_reduction(int n, const Value &value, std::vector<Work> &price) {
		std::vector<int> free_rows, deferred;
		for (int i = 0; i < n; ++i) if (row_to_col[i] == -1) free_rows.push_back(i);
		deferred.reserve(free_rows.size());
		for (int pass = 0; pass < 2 && !free_rows.empty(); ++pass) {
			for (int row : free_rows) {
				for (int attempt = 0; ; ++attempt) {
					int first = 0, second = 1;
					Work best = value(row, first) - price[first];
					Work next = value(row, second) - price[second];
					if (next < best) std::swap(first, second), std::swap(best, next);
					for (int j = 2; j < n; ++j) {
						Work reduced = value(row, j) - price[j];
						if (reduced < best) {
							second = first, next = best;
							first = j, best = reduced;
						} else if (reduced < next) second = j, next = reduced;
					}
					const bool lowers = best < next;
					if (lowers) price[first] -= next - best;
					else if (col_to_row[first] != -1) first = second;
					int displaced = col_to_row[first];
					row_to_col[row] = first;
					col_to_row[first] = row;
					if (displaced == -1) break;
					row_to_col[displaced] = -1;
					if (!lowers || attempt == n - 1) {
						deferred.push_back(displaced);
						break;
					}
					row = displaced;
				}
			}
			free_rows.swap(deferred);
			deferred.clear();
		}
	}
	template<class T>
	void solve(int n, const std::vector<const T *> &a) {
		static_assert(std::is_integral_v<T> && sizeof(T) <= 8 && !std::is_same_v<T, bool>);
		row_to_col.assign(n, -1);
		col_to_row.assign(n, -1);
		if (!n) return;
		using Work = std::conditional_t<(sizeof(T) <= 4), std::int64_t, __int128_t>;
		if (!dense_assignment_detail::monge_assignment<Work>(n, a, false, row_to_col, col_to_row)) {
			auto value = [&](int i, int j) { return Work(a[i][j]); };
			std::vector<Work> price(n);
			dense_assignment_detail::column_reduction<false>(n, a, value, price, row_to_col, col_to_row);
			augmenting_row_reduction(n, value, price);
			dense_assignment_detail::augment(n, n, value, price, row_to_col, col_to_row);
		}
		__int128_t total = 0;
		for (int i = 0; i < n; ++i) total += __int128_t(a[i][row_to_col[i]]);
		assert(total >= std::numeric_limits<Cost>::lowest() && total <= std::numeric_limits<Cost>::max());
		cost = Cost(total);
	}
};

#endif
