#pragma once
#include <vector>

/**
 * Vec3 stores three elements of the same type. In essence, similar to a pair where both elements have to be of the same type.
 */

/*
template <class RT>
class Vec3 {
  public:
    Vec3<RT> (RT first, RT second, RT third):
      first_(first),
      second_(second),
      third_(third) {}

    RT first() {
      return first_;
    }

    RT second() {
      return second_;
    }

    RT third() {
      return third_;
    }
  private:
    RT first_, second_, third_;
};

template <class RT>
Vec3<RT> operator*(const RT scalar) {
  return Vec3<RT>{first_ * scalar, second_ * scalar, third_ * scalar};
} */