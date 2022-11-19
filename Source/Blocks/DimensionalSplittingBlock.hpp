#pragma once

#include "Block.hpp"

#include "Solvers/FWaveSolver1D.hpp"
#include "Tools/Float2D.hpp"

namespace Blocks {
    class DimensionalSplitting: public Block{
        private:
            Solvers::FWaveSolver1D<RealType> solver_;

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

            /**
             * Sets the water height in one row. Also includes the ghost cells at the borders!
             * @param h Array containing all water heights from cell 0 to n+1
             * @param row Row
             */
            void setWaterHeightRow(const RealType* h, int row);
            /**
             * Sets the momentum in one row. Also includes the ghost cells at the borders!
             * @param hu Array containing all x-momentums from cell 0 to n+1
             * @param hv Array containing all y-momentums from cell 0 to n+1
             * @param row Row
             */
            void setMomentumRow(const RealType* hu, const RealType* hv, int row);
            /**
             * Sets the bathymetry in one row. Also includes the ghost cells at the borders!
             * @param h Array containing all bathymetry values from cell 0 to n+1
             * @param row Row
             */
            void setBathymetryRow(const RealType* b, int row);
            /**
             * Sets the water height in one column. Also includes the ghost cells at the borders!
             * @param h Array containing all water heights from cell 0 to n+1
             * @param row Row
             */
            void setWaterHeightColumn(const RealType* h, int col);
            /**
             * Sets the momentum in one column. Also includes the ghost cells at the borders!
             * @param hu Array containing all x-momentums from cell 0 to n+1
             * @param hv Array containing all y-momentums from cell 0 to n+1
             * @param row Row
             */
            void setMomentumColumn(const RealType* hu, const RealType* hv, int col);
            /**
             * Sets the bathymetry in one column. Also includes the ghost cells at the borders!
             * @param h Array containing all bathymetry values from cell 0 to n+1
             * @param row Row
             */
            void setBathymetryColumn(const RealType* b, int col);
    };
};