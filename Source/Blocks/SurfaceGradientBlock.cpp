#include "Blocks/SurfaceGradientBlock.hpp"
#include <cassert>


Blocks::SurfaceGradientBlock::SurfaceGradientBlock(int nx, int ny, RealType dx, RealType dy):
  Block(nx, ny, dx, dy),
  hNetUpdatesLeft_(nx + 1, ny + 2),
  hNetUpdatesRight_(nx + 1, ny + 2),
  huNetUpdatesLeft_(nx + 1, ny + 2),
  huNetUpdatesRight_(nx + 1, ny + 2),
  hNetUpdatesBelow_(nx, ny + 1),
  hNetUpdatesAbove_(nx, ny + 1),
  hvNetUpdatesBelow_(nx, ny + 1),
  hvNetUpdatesAbove_(nx, ny + 1),
  zB_(nx + 2, ny + 2),
  gh_(nx + 2, ny + 2),
  ghu_(nx + 2, ny + 2),
  ghv_(nx + 2, ny + 2) {}

void Blocks::SurfaceGradientBlock::initialiseScenario(RealType offsetX, RealType offsetY, Scenarios::Scenario& scenario, const bool useMultipleBlocks){
    offsetX_ = offsetX;
  offsetY_ = offsetY;

  // Initialize water height and discharge
  for (int i = 1; i <= nx_; i++) {
    for (int j = 1; j <= ny_; j++) {
      RealType x = offsetX + (i - RealType(0.5)) * dx_;
      RealType y = offsetY + (j - RealType(0.5)) * dy_;
      h_[i][j]   = scenario.getWaterHeight(x, y);
      hu_[i][j]  = scenario.getVelocityU(x, y) * h_[i][j];
      hv_[i][j]  = scenario.getVelocityV(x, y) * h_[i][j];
    }
  }

    RealType lowestBath = std::numeric_limits<RealType>::max();

  // Initialize bathymetry
  for (int i = 0; i <= nx_ + 1; i++) {
    for (int j = 0; j <= ny_ + 1; j++) {
      b_[i][j] = scenario.getBathymetry(offsetX + (i - RealType(0.5)) * dx_, offsetY + (j - RealType(0.5f)) * dy_);
      lowestBath = std::fmin(lowestBath, b_[i][j]);
    }
  }

  // Initialize zB

  for (int i = 0; i <= nx_ + 1; i++) {
    for (int j = 0; j <= ny_ + 1; j++) {
      zB_[i][j] = -lowestBath + b_[i][j];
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

void Blocks::SurfaceGradientBlock::initialiseScenarioFromCheckpoint(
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


    RealType lowestBath = std::numeric_limits<RealType>::max();
  // Initialize bathymetry
  for (int i = 0; i <= nx_ + 1; i++) {
    for (int j = 0; j <= ny_ + 1; j++) {
      b_[i][j] = scenario.getBathymetry(offsetX + (i - RealType(0.5)) * dx_, offsetY + (j - RealType(0.5f)) * dy_);
      lowestBath = std::fmin(lowestBath, b_[i][j]);
    }
  }

  // Initialize zB

  for (int i = 0; i <= nx_ + 1; i++) {
    for (int j = 0; j <= ny_ + 1; j++) {
      zB_[i][j] = -lowestBath + b_[i][j];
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

void Blocks::SurfaceGradientBlock::computePredictorStep(){

}