#include "Blocks/DimensionalSplittingBlock.hpp"

#include <cassert>


Blocks::DimensionalSplitting::DimensionalSplitting(int nx, int ny, RealType dx, RealType dy):
  Block(nx, ny, dx, dy),
  hNetUpdatesLeft_(nx + 1, ny + 2),
  hNetUpdatesRight_(nx + 1, ny + 2),
  huNetUpdatesLeft_(nx + 1, ny + 2),
  huNetUpdatesRight_(nx + 1, ny + 2),
  hNetUpdatesBelow_(nx, ny + 1),
  hNetUpdatesAbove_(nx, ny + 1),
  hvNetUpdatesBelow_(nx, ny + 1),
  hvNetUpdatesAbove_(nx, ny + 1) {}




void Blocks::DimensionalSplitting::computeNumericalFluxesY(){
    
#ifndef NDEBUG
  RealType maxWaveSpeedY{0.0};
#endif

  for (int i = 1; i < nx_ + 1; i++) {
    for (int j = 1; j < ny_ + 2; j++) {
      RealType maxEdgeSpeed = RealType(0.0);

      // Uses 1D-FWaveSolver to compute column-updates
      solver_.computeNetUpdates(
        h_[i][j - 1],
        h_[i][j],
        hv_[i][j - 1],
        hv_[i][j],
        b_[i][j - 1],
        b_[i][j],
        hNetUpdatesBelow_[i - 1][j - 1],
        hNetUpdatesAbove_[i - 1][j - 1],
        hvNetUpdatesBelow_[i - 1][j - 1],
        hvNetUpdatesAbove_[i - 1][j - 1],
        maxEdgeSpeed
      );

// Checks for CFL-Condition in y-Direction if Debugflag is set. (precisely: NDEBUG is not set)
#ifndef NDEBUG
      maxWaveSpeedY = std::max(maxWaveSpeedY, maxEdgeSpeed);
#endif
    }
  }
  
  #ifndef NDEBUG
  assert(maxWaveSpeedY != 0);
  assert(maxTimeStep_ < RealType{0.5} * (dy_ / maxWaveSpeedY));
#endif
}


void Blocks::DimensionalSplitting::computeNumericalFluxes() {
  RealType maxWaveSpeed = RealType(0.0);
#ifndef NDEBUG
  RealType maxWaveSpeedArea = RealType(0.0); // may be used to determine speed of a specific wave for example
#endif

  for (int i = 1; i < nx_ + 2; i++) {
    for (int j = 0; j < ny_ + 2; ++j) {
      RealType maxEdgeSpeed = RealType(0.0);

      // Uses 1D-FWaveSolver to compute row-updates
      solver_.computeNetUpdates(
        h_[i - 1][j],
        h_[i][j],
        hu_[i - 1][j],
        hu_[i][j],
        b_[i - 1][j],
        b_[i][j],
        hNetUpdatesLeft_[i - 1][j],
        hNetUpdatesRight_[i - 1][j],
        huNetUpdatesLeft_[i - 1][j],
        huNetUpdatesRight_[i - 1][j],
        maxEdgeSpeed
      );

      // Update the maximum wave speed
      maxWaveSpeed = std::max(maxWaveSpeed, maxEdgeSpeed);
#ifndef NDEBUG
      // this allows to check the wave speed in a specified region while debugging, e.g. to find out the speed of the main wave
      RealType x = i * dx_ + offsetX_;
      RealType y = j * dy_ + offsetY_;
      // area in which to check for the highest wave speed
      if (0 < x && x < 500000 && 0 < y && y < 500000) {
        maxWaveSpeedArea = std::max(maxWaveSpeedArea, maxEdgeSpeed);
      }
#endif
    }
  }

  
  assert(maxWaveSpeed != 0);
  maxTimeStep_ = RealType{0.4} * (dx_ / maxWaveSpeed);


}


void Blocks::DimensionalSplitting::updateUnknowns(RealType dt) {
    

    for (int i = 1; i < nx_ + 1; i++) {
        for (int j = 0; j < ny_ + 2; j++) {
          if (h_[i][j] != 0) {
            h_[i][j] -= dt / dx_ * (hNetUpdatesRight_[i - 1][j] + hNetUpdatesLeft_[i][j]);
            hu_[i][j] -= dt / dx_ * (huNetUpdatesRight_[i - 1][j] + huNetUpdatesLeft_[i][j]);
          }
        }

    }
    
    computeNumericalFluxesY();

    for (int i = 1; i < nx_ + 1; i++) {
        for (int j = 1; j < ny_ + 1; j++) {
          if (h_[i][j] != 0) {
            h_[i][j] -= dt / dy_ * (hNetUpdatesAbove_[i - 1][j - 1] + hNetUpdatesBelow_[i - 1][j]);
            hv_[i][j] -= dt / dy_ * (hvNetUpdatesAbove_[i - 1][j - 1] + hvNetUpdatesBelow_[i - 1][j]);
          }
        }
    }
}
void Blocks::DimensionalSplitting::setWaterHeightRow(const RealType* h, int row){
  for (int i = 0; i < nx_ + 2; i++) {
    h_[i][row] = h[i];
  }
}

void Blocks::DimensionalSplitting::setMomentumRow(const RealType* hu, const RealType* hv, int row){
  for (int i = 0; i < nx_ + 2; i++) {
    hu_[i][row] = hu[i];
    hv_[i][row] = hv[i];
  }
}

void Blocks::DimensionalSplitting::setBathymetryRow(const RealType* b, int row){
  for (int i = 0; i < nx_ + 2; i++) {
    b_[i][row] = b[i];
  }
}

void Blocks::DimensionalSplitting::setWaterHeightColumn(const RealType* h, int col){
  for (int i = 0; i < ny_ + 2; i++) {
    h_[col][i] = h[i];
  }
}

void Blocks::DimensionalSplitting::setMomentumColumn(const RealType* hu, const RealType* hv, int col){
  for (int i = 0; i < ny_ + 2; i++) {
    hu_[col][i] = hu[i];
    hv_[col][i] = hv[i];
  }
}

void Blocks::DimensionalSplitting::setBathymetryColumn(const RealType* b, int col){
  for (int i = 0; i < ny_ + 2; i++) {
    b_[col][i] = b[i];
  }
}

void Blocks::DimensionalSplitting::initialiseScenarioFromCheckpoint(
  RealType offsetX, RealType offsetY, Scenarios::CheckpointScenario& scenario, const bool useMultipleBlocks
) {
  offsetX_ = offsetX;
  offsetY_ = offsetY;

  // Initialize water height and discharge
  for (int i = 1; i <= nx_; i++) {
    for (int j = 1; j <= ny_; j++) {
      RealType x = offsetX + (i - RealType(0.5)) * dx_;
      RealType y = offsetY + (j - RealType(0.5)) * dy_;
      h_[i][j]   = scenario.getWaterHeight(x, y);
      hu_[i][j]  = scenario.getHu(x,y);
      hv_[i][j]  = scenario.getHv(x,y);
    }
  }

  // Initialize bathymetry
  for (int i = 0; i <= nx_ + 1; i++) {
    for (int j = 0; j <= ny_ + 1; j++) {
      b_[i][j] = scenario.getBathymetry(offsetX + (i - RealType(0.5)) * dx_, offsetY + (j - RealType(0.5f)) * dy_);
    }
  }

  // In the case of multiple blocks the calling routine takes care about proper boundary conditions.
  if (useMultipleBlocks == false) {
    // Obtain boundary conditions for all four edges from scenario
    setBoundaryType(BoundaryEdge::Left, scenario.getBoundaryType(BoundaryEdge::Left));
    setBoundaryType(BoundaryEdge::Right, scenario.getBoundaryType(BoundaryEdge::Right));
    setBoundaryType(BoundaryEdge::Bottom, scenario.getBoundaryType(BoundaryEdge::Bottom));
    setBoundaryType(BoundaryEdge::Top, scenario.getBoundaryType(BoundaryEdge::Top));
  }

  // Perform update after external write to variables
  synchAfterWrite();
}