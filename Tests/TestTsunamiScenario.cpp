#include "Scenarios/TsunamiScenario.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <iostream>
#include "Tools/Float2D.hpp"

TEST_CASE("Scenario reads original bathymetry and displacement files correctly and returns the according values"){
  std::string wd =  std::filesystem::current_path();;
    Tools::Float2D<RealType> expectedOriginalBathymetry{10, 10};
    Tools::Float2D<RealType> expectedDisplacement{10, 10};
    //initialize, Bathymetry is just the range [0,100) in natural numbers
    for(int x{0}; x < 10; ++x){
        for(int y{0}; y < 10; ++y){
            expectedOriginalBathymetry[x][y] = RealType(10*x + y);
        }
    }
    //initialize, Displacement is a mix of fractions, negative numbers, negative fractions zeros and natural numbers
    for(int x{0}; x < 5; ++x){
        for(int y{0}; y < 10; ++y){
            expectedDisplacement[x][y] = RealType(10*x + y) + RealType(0.5);
        }
    }
    for(int y{0}; y < 10; ++y){
        expectedDisplacement[5][y] = RealType(10*5 + y) * RealType(-1);
    }
    for(int y{0}; y < 10; ++y){
        expectedDisplacement[6][y] = (RealType(10*5 + y) + RealType(0.5))* RealType(-1);
    }
    for(int y{0}; y < 10; ++y){
        expectedDisplacement[7][y] = RealType(y);
    }
    for(int y{0}; y < 10; ++y){
        expectedDisplacement[8][y] = RealType(0);
    }
    for(int y{0}; y < 10; ++y){
        expectedDisplacement[9][y] = RealType(y);
    }
    std::string filepath1{"/../../TestFiles/Test1BathymetryFile.nc"}; // Hinweis: funktioniert bei mir lokal nicht, indem man den Pfad so angibt, aber vllt bei Linux schon ka
    std::string filepath2{"/../../TestFiles/Test1DisplacementFile.nc"};
    Scenarios::TsunamiScenario tsunamiScenario{filepath1, filepath2, double(20), BoundaryType::Outflow, BoundaryType::Outflow, BoundaryType::Outflow, BoundaryType::Outflow};
    for(int x{0}; x < 10; ++x){
        for(int y{0}; y < 10; ++y){
            REQUIRE(tsunamiScenario.getOriginalBathymetry(RealType(x),RealType(y)) == expectedOriginalBathymetry[y][x]);
        }
    }
    for(int x{0}; x < 10; ++x){
        for(int y{0}; y < 10; ++y){
            REQUIRE(tsunamiScenario.getDisplacement(RealType(x),RealType(y)) == expectedDisplacement[y][x]);
        }
    }
}


//Maybe test floating point numbers
//Test the adding, returns -20/20 for x in [-20;20]
//Test taking nearest point