#pragma once

#include "Block.hpp"
#include "Solvers/FWaveSolver.hpp"
#include "Tools/Float2D.hpp"

namespace Blocks {
    class DimensionalSplitting: public Block{
        private:
            Solvers::FWaveSolver1d<RealType> solver_;

            //! net-updates for the heights of the cells on the left sides of the vertical edges.
    Tools::Float2D<RealType> hNetUpdatesLeft_;
    //! net-updates for the heights of the cells on the right sides of the vertical edges.
    Tools::Float2D<RealType> hNetUpdatesRight_;

    //! net-updates for the x-momentums of the cells on the left sides of the vertical edges.
    Tools::Float2D<RealType> huNetUpdatesLeft_;
    //! net-updates for the x-momentums of the cells on the right sides of the vertical edges.
    Tools::Float2D<RealType> huNetUpdatesRight_;

    //! net-updates for the heights of the cells below the horizontal edges.
    Tools::Float2D<RealType> hNetUpdatesBelow_;
    //! net-updates for the heights of the cells above the horizontal edges.
    Tools::Float2D<RealType> hNetUpdatesAbove_;

    //! net-updates for the :computeNumericalFly-momentums of the cells below the horizontal edges.
    Tools::Float2D<RealType> hvNetUpdatesBelow_;
    //! net-updates for the y-momentums of the cells above the horizontal edges.
    Tools::Float2D<RealType> hvNetUpdatesAbove_;

            void computeNumericalFluxesY();

        public:
            DimensionalSplitting(int nx, int ny, RealType dx, RealType dy);

            void computeNumericalFluxes();

            void updateUnknowns(RealType dt);
    };
};