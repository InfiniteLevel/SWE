#pragma once
#include <vector>

/**
 * Vec2 stores two elements of the same type. In essence, a pair where both elements have to be of the same type.
 */
template <class RT>
using Vec2 = std::pair<RT, RT>;

template <class RT>
Vec2<RT> operator-(const Vec2<RT> l, const Vec2<RT> r) {
  return Vec2<RT>{l.first - r.first, l.second - r.second};
}