---
title: 約数包除（約数・倍数のゼータ変換・メビウス変換）
documentation_of: //math/divisor_transform.hpp
library_category: math/number_theory
---

正整数の添字に対して、約数和・倍数和を求めるゼータ変換と、それぞれの逆変換であるメビウス変換を行います。例えば、`a[d]` に最大公約数が `d` の倍数である組の個数を入れて倍数のメビウス変換を行うと、`a[d]` に最大公約数がちょうど `d` である組の個数を得られます。

```cpp
#include "lib/math/divisor_transform.hpp"
#include <cassert>
#include <vector>

int main() {
	std::vector<long long> a{0, 1, 2, 3, 4};
	auto primes = prime_sieve(a.size());
	divisor_zeta_transform(a, primes);
	assert((a == std::vector<long long>{0, 1, 3, 4, 7}));
	divisor_mobius_transform(a, primes);
	multiple_zeta_transform(a, primes);
	assert((a == std::vector<long long>{0, 10, 6, 3, 4}));
	multiple_mobius_transform(a, primes);
	assert((a == std::vector<long long>{0, 1, 2, 3, 4}));
}
```

配列の長さを $$n$$ とし、要素の加減算を定数時間とします。各関数は `std::vector<T>& a` をその場で書き換え、戻り値は `void` です。

| 関数 | 内容 | 時間 |
| --- | --- | --- |
| `divisor_zeta_transform(a)` | `a[i]` を元の `a[d]` の約数和（`d` は `i` の約数）にする | $$O(n\log\log n)$$ |
| `divisor_mobius_transform(a)` | `divisor_zeta_transform` の逆変換 | $$O(n\log\log n)$$ |
| `multiple_zeta_transform(a)` | `a[i]` を元の `a[d]` の倍数和（`d` は `i` の倍数）にする | $$O(n\log\log n)$$ |
| `multiple_mobius_transform(a)` | `multiple_zeta_transform` の逆変換 | $$O(n\log\log n)$$ |

処理する添字は `1 <= i < a.size()` です。添字 0 はそのまま残します。空配列も渡せます。`T` の加算は可換とし、ゼータ変換には `+=`、メビウス変換にはその逆演算である `-=` を使います。整数で使う場合、途中の値も型に収まる必要があります。

どの関数にも第 2 引数 `const std::vector<std::size_t>& primes` として `prime_sieve(a.size())` の返り値を渡せます。省略時は呼び出しごとに素数列を求めます。

長さ $$n$$ の配列に対し、各関数は $$O(n\log\log n)$$ 時間です。追加空間は素数列を渡す場合 $$O(1)$$、省略時は $$O(n)$$ です。事前計算に使う `prime_sieve(n)` の計算量と返り値の空間は [素数列挙](prime_sieve.md) を参照してください。
