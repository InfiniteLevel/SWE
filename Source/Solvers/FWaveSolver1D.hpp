#pragma once
#include <cmath>
#include <vector>
#include "HelperFunctions.hpp"
#include "Matrix2x2.hpp"
#include "Vec2.hpp"
#include <cassert>



namespace Solvers{
template <class RT>
class FWaveSolver1D {
    public:
        using VecUpdate = Vec2<Vec2<RT>>;  //consists of two Vectors
        /**
         * @brief Wrapper method: Computes the Net-Updates of columns left and right to the edge 
         * in compliance to the method signature used by WavePropagationBlock
         * 
         * @param h_l left height column
         * @param h_r right height column
         * @param hu_l momentum left column
         * @param hu_r momentum right column
         * @param b_1 bathymetry left column
         * @param b_2 bathymetry right column 
         * @param hNetUpdatesLeft height change of left column
         * @param hNetUpdatesRight height change of right column
         * @param huNetUpdatesLeft momentum change of left column
         * @param huNetUpdatesRight momentum change of left column
         * @param maxEdgeSpeed fastest absolute wave speed (Eigenvalue)
         * @return Vec2
         */
        Vec2<RT> computeNetUpdates(RT  h_l, RT  h_r, RT  hu_l, RT  hu_r, RT  b_1, RT  b_2, RT& hNetUpdatesLeft,
                                   RT& hNetUpdatesRight, RT& huNetUpdatesLeft, RT& huNetUpdatesRight,RT& maxEdgeSpeed) {
          RT        lambda_1;
          RT        lambda_2;
          VecUpdate solution = fwave_solve(Vec2<RT>{h_l,hu_l}, Vec2<RT>{h_r,hu_r}, lambda_1, lambda_2, b_1, b_2);
          hNetUpdatesLeft = solution.first.first;
          huNetUpdatesLeft = solution.first.second;
          hNetUpdatesRight = solution.second.first;
          huNetUpdatesRight = solution.second.second;


          if(lambda_1 < 0 && lambda_2 < 0){
            lambda_2 = 0;
          }else if(lambda_1 > 0 && lambda_2 > 0){
            lambda_1 = 0;
          }
          maxEdgeSpeed = std::max(std::fabs(lambda_1), std::fabs(lambda_2));
          return Vec2<RT>{lambda_1, lambda_2};
        }

    private:
        /**
         * @brief In-depth method that computes the Net-Updates of left and right finite volume column
         * 
         * @param q_l Quantities of the left column (height and momentum)
         * @param q_r Quantities of the right column (height and momentum)
         * @param lambda_1 Eigenvalue of the left-going wave
         * @param lambda_2 Eigenvalue of the right-going wave
         * @return VecUpdate [A-DQ,A+DQ], two Vectors returned as a pair.
         */
        VecUpdate fwave_solve(Vec2<RT> q_l, Vec2<RT> q_r, RT& lambda_1, RT& lambda_2, RT b_l, RT b_r) {

          // both cells are dry
          if ((q_l.first == q_r.first && q_l.second == q_r.second) || (q_l.first == 0 && q_r.first == 0)) {
            lambda_1 = 0;
            lambda_2 = 0;
            return VecUpdate{Vec2<RT>{0, 0}, Vec2<RT>{0, 0}};
          }
          // left cell dry, right cell wet
          if (q_l.first == 0) {
            q_l.first = q_r.first;
            q_l.second = - q_r.second;
            b_l = b_r;
          }

          // left cell wet, right cell dry
          if (q_r.first == 0) {
            q_r.first = q_l.first;
            q_r.second = - q_l.second;
            b_r = b_l;
          }

          //ql == qr
          if (q_l.first == q_r.first && q_l.second == q_r.second && b_l == b_r) {
            lambda_1 = 0;
            lambda_2 = 0;
            return {Vec2<RT>{0, 0}, Vec2<RT>{0, 0}};
          }


          RT h_Roe{0.5 * (q_l.first + q_r.first)};
          // auto& [h_l,hu_l] = q_l; //TODO

          assert(q_l.first != 0);
          assert(q_r.first != 0);
          RT u_l = q_l.second / q_l.first;
          RT u_r = q_r.second / q_r.first;

          RT       sqrt_h_r        = sqrt(q_l.first);
          RT       sqrt_h_l        = sqrt(q_r.first);

          assert((sqrt_h_l + sqrt_h_r) != 0);
          RT       u_Roe           = (u_l * sqrt_h_l + (u_r * sqrt_h_r)) / (sqrt_h_l + sqrt_h_r);
          Vec2<RT> roe_eigenvalues = Eigenvalues::roeEigenvalues(h_Roe, u_Roe);
          // return Lambdas by reference (return parameter)
          lambda_1 = roe_eigenvalues.first;
          lambda_2 = roe_eigenvalues.second;

          Vec2<RT> r_Roe_1{1, roe_eigenvalues.first};
          Vec2<RT> r_Roe_2{1, roe_eigenvalues.second};

          Vec2<RT> deltaFlux = Flux::deltaFlux(q_l.first, u_l, q_r.first, u_r);
          
          Vec2<RT> bathymetryTerm = Flux::bathymetryTerm(b_l,b_r,q_l.first, q_r.first);

          Vec2<RT> alphas = Flux::alphaVector(r_Roe_1, r_Roe_2, deltaFlux-bathymetryTerm);

          // multiply r_Roe_1 by alpha_1, the first entry in the alphas vector
          Vec2<RT> z_1{r_Roe_1.first * alphas.first, r_Roe_1.second * alphas.first};
          // multiply r_Roe_2 by alpha_2 the second entry in the alphas vector
          Vec2<RT> z_2{r_Roe_2.first * alphas.second, r_Roe_2.second * alphas.second};

          // the first entry is the left update, the second one the right update
          VecUpdate solution{Vec2<RT>{0, 0}, Vec2<RT>{0, 0}};

          // distinguish between positive and negative eigenvalues and add the Z_ps to the corresponding update vectors
          if (roe_eigenvalues.first < 0) {
            solution.first = z_1;
          } else if (roe_eigenvalues.first > 0) {
            solution.second = z_1;
          }
          if (roe_eigenvalues.second < 0) {
            solution.first = Vec2<RT>{solution.first.first + z_2.first, solution.first.second + z_2.second};
          } else if (roe_eigenvalues.second > 0) {
            solution.second = Vec2<RT>{solution.second.first + z_2.first, solution.second.second + z_2.second};
          }
          return solution;
        }
};
}