#pragma once
#include "Vec2.hpp"
#include <cassert>
#include <memory>

/**
 * Matrix2x2 is a concrete implementation for a general 2x2 matrix.
 */
template <class RT>
class Matrix2x2 {
    public:
    /**
     * @brief Construct a new 2x2 matrix [Row,Column]
     * (0,0 | 0,1)  
     * (1,0 | 1,1)
     * @param a Entry [0,0]
     * @param b Entry [0,1]
     * @param c Entry [1,0]
     * @param d Entry [1,1]
     */
      Matrix2x2(RT a, RT b, RT c, RT d) {
        data_    = std::unique_ptr<RT[]>(new RT[4]);
        data_[0] = a;
        data_[1] = b;
        data_[2] = c;
        data_[3] = d;
        }

        /**
         * @brief Invert the matrix-object.
         *
         */
        void inverse(){
          RT coefficient = data_[0] * data_[3] - data_[1] * data_[2];
          assert(coefficient != 0);
          coefficient = 1 / coefficient;
          std::unique_ptr<RT[]> inverse_matrix(new RT[4]);
          inverse_matrix[0] = coefficient * data_[3];
          inverse_matrix[1] = coefficient * data_[1] * (-1);
          inverse_matrix[2] = coefficient * data_[2] * (-1);
          inverse_matrix[3] = coefficient * data_[0];
          data_             = std::move(inverse_matrix);
        }



        /**
         * @brief Retrieve matrix content at specific indices. Indices start 0.
         * 
         * @param row Row index
         * @param column Column index
         * @return RT Content of cell [row,column]
         */
        RT get(size_t row, size_t column) {
          if (row == 0) {
            if (column == 0) {
              return data_[0];
            } else if (column == 1) {
              return data_[1];
            }
          }

          else if (row == 1) {
            if (column == 0) {
              return data_[2];
            } else if (column == 1) {
              return data_[3];
            }
          }

          throw std::exception();
        }

        /**
         * @brief Wrapper method for retrieving matrix content; Accepts the indices as a pair
         * @param i A pair of row- and column-index
         * @return RT Content of cell [pair.first,pair.second]
         */
        RT get(std::pair<size_t, size_t> (i)) {
          return get(i.first, i.second);
        }

        /**
         * Multiplies the matrix with a Vec2 of the same type
         * @param v vector of size 2 with the same type as the matrix
         * @return resulting vector of the multiplication
         */
        Vec2<RT> operator*(const Vec2<RT> v) const{
            return Vec2<RT>{data_[0]*v.first + data_[1]*v.second, data_[2]*v.first+ data_[3]*v.second};
        }
      private:
        std::unique_ptr<RT[]> data_;
};