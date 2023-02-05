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
  zB_(nx + 2, ny + 2){}

RealType Blocks::SurfaceGradientBlock::minmodLimiter(RealType a, RealType b) { return fmax(0, fmin(a, b)); }

RealType Blocks::SurfaceGradientBlock::vanLeerLimiter(RealType a, RealType b) {
  if (a == 0 && b == 0) {
    return 0;
  }
  return (a * fabs(b) + fabs(a) * b) / (fabs(a) + fabs(b));
}

RealType Blocks::SurfaceGradientBlock::superbeeLimiter(RealType a, RealType b) {
  RealType s = b >= 0 ? 1 : -1;
  return s * fmax(fmax(0, fmin(2 * fabs(b), s * a)), fmin(fabs(b), 2 * s * a));
}

RealType Blocks::SurfaceGradientBlock::computeGradient(
  RealType                                    left,
  RealType                                    middle,
  RealType                                    right,
  RealType                                    distance,
  std::function<RealType(RealType, RealType)> limiter = Blocks::SurfaceGradientBlock::vanLeerLimiter
) {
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


void Blocks::SurfaceGradientBlock::computeNumericalFluxesY(){
    
#ifndef NDEBUG
  RealType maxWaveSpeedY{0.0};
#endif
//shared(nx_, ny_, h_, hv_, b_, hNetUpdatesBelow_, hNetUpdatesAbove_, hvNetUpdatesBelow_, hvNetUpdatesAbove_)
  #pragma omp parallel for default(shared) schedule(runtime)
  for (int i = 1; i < nx_ + 1; i++) {
    for (int j = 1; j < ny_ + 2; j++) {
      RealType maxEdgeSpeed = RealType(0.0);
      //calculate h using sgm
      RealType lowerGradient, upperGradient;
      RealType eta_j  = h_[i][j] + zB_[i][j];
      RealType eta_jm1 = h_[i][j - 1] + zB_[i][j - 1];
      /* naming convention: eta_jm1 is eta_(j-1), eta_jp1 is eta_(j+1) etc. */
      /*
       * Use the gradient between eta_(j-2), eta_(j-1) and eta_j to better estimate eta at the interface between
       * cell j-1 and cell j from the lower side
       */
      if(j == 1){
        //Edge case for the lowermost ghost cell
        lowerGradient = (eta_j - eta_jm1) / dy_;
      }else{
        RealType eta_jm2 = h_[i][j - 2] + zB_[i][j - 2];
        lowerGradient = computeGradient(eta_jm2, eta_jm1, eta_j, dy_);
      }

      if(i == ny_ + 1){
        //Edge case for the uppermost ghost cell
        upperGradient = (eta_j - eta_jm1) / dy_;
      }else{
        RealType eta_jp1 = h_[i][j + 1] + zB_[i][j + 1];
        upperGradient = computeGradient(eta_jm1, eta_j, eta_jp1, dy_);
      }
      RealType etaLowerEdge = eta_jm1 + RealType(0.5) * dy_ * lowerGradient;
      RealType etaUpperEdge = eta_j - RealType(0.5) * dy_ * upperGradient;
      RealType zB_jmonehalf = RealType(0.5) * (zB_[i][j - 1] + zB_[i][j]);
      RealType hlower = etaLowerEdge - zB_jmonehalf;
      RealType hupper = etaUpperEdge - zB_jmonehalf;

      //calculate hv using sgm
      RealType ghv_j  = g * hv_[i][j];
      RealType ghv_jm1 = g * hv_[i][j - 1];
      if(j == 1){
        lowerGradient = (ghv_j - ghv_jm1) / dy_;
      }else{
        RealType ghv_jm2 = g * hv_[i][j - 2];
        lowerGradient = computeGradient(ghv_jm2, ghv_jm1, ghv_j,  dy_);
      }

      /*
       * Use the gradient between eta_(j-1), eta_j and eta_(j+1) to better estimate eta at the interface between
       * cell j-1 and cell j from the upper side
       */
      if(i == ny_ + 1){
        upperGradient = (ghv_j - ghv_jm1) / dy_;
      }else{
        RealType ghv_jp1 = g * hv_[i][j + 1];
        upperGradient = computeGradient(ghv_jm1, ghv_j, ghv_jp1, dy_);
      }


      RealType ghvlower = ghv_jm1 + RealType(0.5) * dy_ * lowerGradient;
      RealType ghvupper = ghv_j - RealType(0.5) * dy_ * upperGradient;

      RealType hvlower = ghvlower / g;
      RealType hvupper = ghvupper / g;

      // Uses 1D-FWaveSolver to compute column-updates
      //maybe set bathymetry to 0, as it is already incorporated in the height
      solver_.computeNetUpdates(
        hlower,
        hupper,
        hvlower,
        hvupper,
        0, //should b be zero since b is already included in the calculation of h,... in the form of zb?
        0,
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
  //assert(maxTimeStep_ < RealType{0.5} * (dy_ / maxWaveSpeedY));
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
      RealType leftGradient, rightGradient;
      RealType eta_i = h_[i][j] + zB_[i][j]; // naming convention: eta_im1 is eta_(i-1), eta_ip1 is eta_(i+1) etc.

      /*
       * Use the gradient between eta_(i-2), eta_(i-1) and eta_i to better estimate eta at the interface between
       * cell i-1 and cell i from the left side
       */
      RealType eta_im1 = h_[i - 1][j] + zB_[i - 1][j];
      if(i == 1){
        //Edge case for the leftmost ghost cell
        leftGradient = (eta_i - eta_im1) / dx_;
      }else{
        RealType eta_im2 = h_[i - 2][j] + zB_[i - 2][j];
        leftGradient = computeGradient(eta_im2, eta_im1, eta_i, dx_);
      }

      /*
       * Use the gradient between eta_(i-1), eta_i and eta_(i+1) to better estimate eta at the interface between
       * cell i-1 and cell i from the right side
       */
      if(i == nx_ + 1){
        //Edge case for the rightmost ghost cell
        rightGradient = (eta_i - eta_im1) / dx_;
      }else{
        RealType eta_ip1 = h_[i + 1][j] + zB_[i + 1][j];
        rightGradient = computeGradient(eta_im1, eta_i, eta_ip1, dx_);
      }
      RealType etaLeftEdge = eta_im1 + RealType(0.5) * dx_ * leftGradient;
      RealType etaRightEdge = eta_i - RealType(0.5) * dx_ * rightGradient;
      RealType zB_imonehalf = RealType(0.5) * (zB_[i - 1][j] + zB_[i][j]); // zB_(i-1/2)
      RealType hl = etaLeftEdge - zB_imonehalf;
      RealType hr = etaRightEdge - zB_imonehalf;

      //calculate hu using sgm
      RealType ghu_i  = g * hu_[i][j];
      RealType ghu_im1 = g * hu_[i - 1][j];
      RealType ghu_im2;
      if(i == 1){
        leftGradient = (ghu_i - ghu_im1) / dx_;
      }else{
        ghu_im2      = g * hu_[i - 2][j];
        leftGradient = computeGradient(ghu_im2, ghu_im1, ghu_i, dx_);
      }

      /*
       * Use the gradient between eta_(i-1), eta_i and eta_(i+1) to better estimate eta at the interface between
       * cell i-1 and cell i from the right side
       */
      if(i == nx_ + 1){
        rightGradient = (ghu_i - ghu_im1) / dx_;
      }else{
        RealType ghu_ip1 = g * hu_[i + 1][j];
        rightGradient = computeGradient(ghu_im1, ghu_i, ghu_ip1, dx_);
      }


      RealType ghul = ghu_im1 + RealType(0.5) * dx_ * leftGradient;
      RealType ghur = ghu_i - RealType(0.5) * dx_ * rightGradient;

      RealType hul = ghul / g;
      RealType hur = ghur / g;

      // Uses 1D-FWaveSolver to compute row-updates
      //maybe set bathymetry to 0, as it is already incorporated in the height
      solver_.computeNetUpdates(
        hl,
        hr,
        hul,
        hur,
        0, //should b be zero since b is already included in the calculation of h,... in the form of zb?
        0,
        hNetUpdatesLeft_[i - 1][j],
        hNetUpdatesRight_[i - 1][j],
        huNetUpdatesLeft_[i - 1][j],
        huNetUpdatesRight_[i - 1][j],
        maxEdgeSpeed
      );
      maxWaveSpeed = std::max(maxWaveSpeed, maxEdgeSpeed);
    }
  }

  
  assert(maxWaveSpeed != 0);
  maxTimeStep_ = RealType{1} * (dx_ / maxWaveSpeed);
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