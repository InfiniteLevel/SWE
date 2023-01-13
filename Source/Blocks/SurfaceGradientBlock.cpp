#include "Blocks/SurfaceGradientBlock.hpp"
#include <cassert>

constexpr RealType g = 9.81;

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

RealType Blocks::SurfaceGradientBlock::minmodLimiter(RealType a, RealType b){
  return fmax(0, fmin(a,b));
}

RealType vanLeerLimiter(RealType a, RealType b){
  if(a ==0 && b == 0){
    return 0;
  }
  return (a*fabs(b) + fabs(a)*b)/(fabs(a) + fabs(b));
}

RealType superbeeLimiter(RealType a, RealType b) {
  RealType s = b >= 0 ? 1 : -1;
  return s * fmax(fmax(0, fmin(2 * fabs(b), s * a)), fmin(fabs(b), 2 * s * a));
}

RealType Blocks::SurfaceGradientBlock::computeGradient(RealType left, RealType middle, RealType right, RealType distance, std::function<RealType(RealType, RealType)> limiter = superbeeLimiter){
  return limiter(((right - middle) / distance), ((middle - left) / distance));
}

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

/*void Blocks::SurfaceGradientBlock::computePredictorStep(RealType dt){
    for(int i = 1; i < nx_ + 1; ++i){
        for(int j = 1; j < ny_ + 1; ++j){
            gh_[i][j] = g * h_[i][j] - (dt/(2*dx_*dy_))*();
        }
    }
}*/

void Blocks::SurfaceGradientBlock::computeNumericalFluxesY(){
    
#ifndef NDEBUG
  RealType maxWaveSpeedY{0.0};
#endif
//shared(nx_, ny_, h_, hv_, b_, hNetUpdatesBelow_, hNetUpdatesAbove_, hvNetUpdatesBelow_, hvNetUpdatesAbove_)
//update the original height or the "surface gradient height"? -> overwrite h_, hu_, hv_ with the newly calculated values or pass the calculated value?
  #pragma omp parallel for default(shared) schedule(runtime)
  for (int i = 1; i < nx_ + 1; i++) {
    for (int j = 1; j < ny_ + 2; j++) {
      RealType maxEdgeSpeed = RealType(0.0);
      //calculate h using sgm
      RealType etajm1 = h_[i][j - 1] + zB_[i][j - 1];
      RealType etajm2;
      if(j == 1){
        etajm2 = etajm1;
      }else{
        etajm2 = h_[i][j - 2] + zB_[i][j - 2];
      }
      RealType etaj = h_[i][j] + zB_[i][j];
      RealType etajp1;
      if(i == ny_ + 1){
        etajp1 = etaj;
      }else{
        etajp1 = h_[i][j + 1] + zB_[i][j + 1];
      }
      //check indices from hereon
      RealType etaLowerEdge = etajm1 + RealType(0.5) * dy_ * computeGradient(etajm2, etajm1, etaj, dy_);
      RealType etaUpperEdge = etaj - RealType(0.5) * dy_ * computeGradient(etajm1, etaj, etajp1, dy_);
      //DONE?: need to define the height and bathymetry next to the ghost cells, so that the gradient of eta can be calculated within the ghost layers, it might be possible to define the gradient there as constant, such that there is no slope in the ghost cells, since outward from there, no cells exist
      RealType zBjmonehalf = RealType(0.5) * (zB_[i][j - 1] + zB_[i][j]);
      RealType hlower = etaLowerEdge - zBjmonehalf;
      RealType hupper = etaUpperEdge - zBjmonehalf;

      //calculate hv using sgm
      RealType ghvj = g * hv_[i][j];
      RealType ghvjm1 = g * hv_[i][j - 1];
      RealType ghvjm2;
      if(j == 1){
        ghvjm2 = ghvjm1;
      }else{
        ghvjm2 = g * hv_[i][j - 2];
      }
      RealType ghvjp1;
      if(i == ny_ + 1){
        ghvjp1 = ghvj;
      }else{
        ghvjp1 = g * hv_[i][j + 1];
      }


      RealType ghvlower = ghvjm1 + RealType(0.5) * dy_ * computeGradient(ghvjm2,ghvjm1, ghvj,  dy_);
      RealType ghvupper = ghvj - RealType(0.5) * dy_ * computeGradient(ghvjm1,ghvj, ghvjp1, dy_);

      RealType hvlower = ghvlower / g;
      RealType hvupper = ghvupper / g;

      // Watch out, especially for y-direction: equations (27 and 28) also use delta x!!!

      // Uses 1D-FWaveSolver to compute column-updates
      //maybe set bathymetry to 0, as it is already incorporated in the height
      solver_.computeNetUpdates(
        hlower,
        hupper,
        hvlower,
        hvupper,
        b_[i][j - 1], //should b be zero since b is already included in the calculation of h,... in the form of zb?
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


void Blocks::SurfaceGradientBlock::computeNumericalFluxes() {
  RealType maxWaveSpeed = RealType(0.0);
#ifndef NDEBUG
  RealType maxWaveSpeedArea = RealType(0.0); // may be used to determine speed of a specific wave for example
#endif
  //shared(nx_, ny_, h_, hu_, b_, hNetUpdatesLeft_, hNetUpdatesRight_, huNetUpdatesLeft_, huNetUpdatesRight_), 
  #pragma omp parallel for default(shared) reduction(max:maxWaveSpeed) schedule(runtime)
  for (int i = 1; i < nx_ + 2; i++) {
    for (int j = 0; j < ny_ + 2; ++j) {
      RealType maxEdgeSpeed = RealType(0.0);

      //calculate h using sgm
      RealType etaim1 = h_[i - 1][j] + zB_[i - 1][j];
      RealType etaim2;
      if(i == 1){
        etaim2 = etaim1;
      }else{
        etaim2 = h_[i - 2][j] + zB_[i - 2][j];
      }
      RealType etai = h_[i][j] + zB_[i][j];
      RealType etaip1;
      if(i == nx_ + 1){
        etaip1 = etai;
      }else{
        etaip1 = h_[i + 1][j] + zB_[i + 1][j];
      }
      //check indices from hereon
      RealType etaLeftEdge = etaim1 + RealType(0.5) * dx_ * computeGradient(etaim2,etaim1, etai, dx_);
      RealType etaRightEdge = etai - RealType(0.5) * dx_ * computeGradient(etaim1, etai, etaip1, dx_);
      //DONE?: need to define the height and bathymetry next to the ghost cells, so that the gradient of eta can be calculated within the ghost layers, it might be possible to define the gradient there as constant, such that there is no slope in the ghost cells, since outward from there, no cells exist
      RealType zBimonehalf = RealType(0.5) * (zB_[i - 1][j] + zB_[i][j]);
      RealType hl = etaLeftEdge - zBimonehalf;
      RealType hr = etaRightEdge - zBimonehalf;

      //calculate hu using sgm
      RealType ghui = g * hu_[i][j];
      RealType ghuim1 = g * hu_[i - 1][j];
      RealType ghuim2;
      if(i == 1){
        ghuim2 = ghuim1;
      }else{
        ghuim2 = g * hu_[i - 2][j];
      }
      RealType ghuip1;
      if(i == nx_ + 1){
        ghuip1 = ghui;
      }else{
        ghuip1 = g * hu_[i + 1][j];
      }


      RealType ghul = ghuim1 + RealType(0.5) * dx_ * computeGradient(ghuim2,ghuim1, ghui, dx_);
      RealType ghur = ghui - RealType(0.5) * dx_ * computeGradient(ghuim1,ghui, ghuip1, dx_);

      RealType hul = ghul / g;
      RealType hur = ghur / g;

      // Watch out, especially for y-direction: equations (27 and 28) also use delta x!!!
      // Uses 1D-FWaveSolver to compute row-updates
      solver_.computeNetUpdates(
        hl,
        hr,
        hul,
        hur,
        b_[i - 1][j], //should b be zero since b is already included in the calculation of h,... in the form of zb?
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


void Blocks::SurfaceGradientBlock::updateUnknowns(RealType dt) {
    //shared(nx_, ny_, dt, dx_, h_, hu_, hNetUpdatesRight_, hNetUpdatesLeft_, huNetUpdatesRight_, huNetUpdatesLeft_)
    #pragma omp parallel for default(shared) schedule(runtime)
    for (int i = 1; i < nx_ + 1; i++) {
        for (int j = 0; j < ny_ + 2; j++) {
          if (h_[i][j] != 0) {
            h_[i][j] -= dt / dx_ * (hNetUpdatesRight_[i - 1][j] + hNetUpdatesLeft_[i][j]);
            hu_[i][j] -= dt / dx_ * (huNetUpdatesRight_[i - 1][j] + huNetUpdatesLeft_[i][j]);
          }
            if (h_[i][j] < 0) {
              h_[i][j] = hu_[i][j] = hv_[i][j] = RealType(0.0);
            } else if (h_[i][j] < 0.1) {
              hu_[i][j] = hv_[i][j] = RealType(0.0);
            }
        }

    }
        
    computeNumericalFluxesY();
  //shared(nx_, ny_, dt, dx_, h_, hv_, hNetUpdatesAbove_, hNetUpdatesBelow_, hvNetUpdatesAbove_, hvNetUpdatesBelow_) //maybe private(i,j)
    #pragma omp parallel for default(shared) schedule(runtime)
    for (int i = 1; i < nx_ + 1; i++) {
        for (int j = 1; j < ny_ + 1; j++) {
          if (h_[i][j] != 0) {
            h_[i][j] -= dt / dy_ * (hNetUpdatesAbove_[i - 1][j - 1] + hNetUpdatesBelow_[i - 1][j]);
            hv_[i][j] -= dt / dy_ * (hvNetUpdatesAbove_[i - 1][j - 1] + hvNetUpdatesBelow_[i - 1][j]);
          }
          if (h_[i][j] < 0) {
              h_[i][j] = hu_[i][j] = hv_[i][j] = RealType(0.0);
            } else if (h_[i][j] < 0.1) {
              hu_[i][j] = hv_[i][j] = RealType(0.0);
            }
        }
    }
}
#pragma clang diagnostic pop