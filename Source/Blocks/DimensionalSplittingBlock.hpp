#pragma once

#include "Block.hpp"

#include "Solvers/FWaveSolver1D.hpp"
#include "Tools/Float2D.hpp"
#include "Scenarios/CheckpointScenario.hpp"
#include "Scenarios/Scenario.hpp"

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

    /**
     * @brief Computes new numerical fluxes in x-direction
     * \note{only called after computeNumericalFluxes}
     */
    void computeNumericalFluxesY();

  public:
    /**
     * @brief Construct a new Blocks::DimensionalSplitting::DimensionalSplitting - Block
     *
     * @param nx number of cells in x-direction of the computational domain
     * @param ny number of cells in y-direction of the computational domain
     * @param dx Mesh-size of the cartesian grid in x-direction
     * @param dy Mesh-size of the cartesian grid in y-direction
     */
    DimensionalSplitting(int nx, int ny, RealType dx, RealType dy);

    /**
     * @brief Computes new numerical fluxes in x-direction
     *
     */
    void computeNumericalFluxes();

    /**
     * @brief Updates all Cells: first x-Fluxes are applied, afterwards y-Fluxes are computed by 
     * computeNumericalFluxesY() and applied.
     * \note Important: Call computeNumericalFluxes() before calling this function!
     * @param dt Size of the time step
     */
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

            void initialiseScenarioFromCheckpoint(RealType offsetX, RealType offsetY, Scenarios::CheckpointScenario& scenario, const bool useMultipleBlocks);

            /**
             * Checks whether location (x, y) has a deviation in water height from the sea level. If location (x, y) is
             * a dry cell, i.e. water height is not greater than 0 at that point, this function will instead look for
             * nearby wet cells. It iteratively increases the distance and looks for wet cells along the x-axis, the y-axis
             * and the diagonals, starting from the original location (x, y).
             * @param x x-coordinate of location
             * @param y y-coordinate of location
             * @param minimumWaveHeight minimum deviation in water height from the sea level in meters that will successfully be registered as a wave. Default is 1 meter
             */
            bool checkForWave(RealType x, RealType y, RealType minimumWaveHeight=1);
    };
} // namespace Blocks