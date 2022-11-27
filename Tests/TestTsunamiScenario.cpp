#include "Scenarios/TsunamiScenario.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <iostream>
#include "Tools/Float2D.hpp"

TEST_CASE("Scenario reads original bathymetry and displacement files correctly and returns the according values"){
    Tools::Float2D<RealType> expectedOriginalBathymetry{10, 10};
    Tools::Float2D<RealType> expectedDisplacement{10, 10};
    Tools::Float2D<RealType> expectedBathymetry{10, 10};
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
    for(int x{0}; x < 10; ++x){
        for(int y{0}; y < 10; ++y){
            auto expectedRes = expectedOriginalBathymetry[x][y] + expectedDisplacement[x][y];
            if(-20 <= expectedRes && expectedRes < 0){
                expectedRes = RealType(-20);
            }else if(0 <= expectedRes && expectedRes <= 20){
                expectedRes = RealType(20);
            }
            expectedBathymetry[x][y] = expectedRes;
        }
    }
    std::string filepath1{"../../TestFiles/Test1BathymetryFile.nc"}; // Hinweis: funktioniert bei mir lokal nicht, indem man den Pfad so angibt, aber vllt bei Linux schon ka
    std::string filepath2{"../../TestFiles/Test1DisplacementFile.nc"};
    Scenarios::TsunamiScenario tsunamiScenario{filepath1, filepath2, double(20), BoundaryType::Outflow, BoundaryType::Outflow, BoundaryType::Outflow, BoundaryType::Outflow};
    //test reading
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
    //test adding, rounds numbers in [-20,0) -20, numbers in [0,20] to 20
    for(int x{0}; x < 10; ++x){
        for(int y{0}; y < 10; ++y){
            REQUIRE(tsunamiScenario.getBathymetry(RealType(x),RealType(y)) == (expectedBathymetry[y][x]));
        }
    }
}

TEST_CASE("Scenario returns bathymetry of nearest defined position when prompted with values there are no direct coordinates for"){
    std::string filepath{"../../TestFiles/TestInbetweenBathymetryDisplacement.nc"};
    Scenarios::TsunamiScenario tsunamiScenario{filepath, filepath, double(20), BoundaryType::Outflow, BoundaryType::Outflow, BoundaryType::Outflow, BoundaryType::Outflow};
    REQUIRE(tsunamiScenario.getOriginalBathymetry(RealType(2), RealType(2)) == 400);
    REQUIRE(tsunamiScenario.getOriginalBathymetry(RealType(8), RealType(2)) == 600);
    REQUIRE(tsunamiScenario.getOriginalBathymetry(RealType(2), RealType(8)) == 1000);
    REQUIRE(tsunamiScenario.getOriginalBathymetry(RealType(6), RealType(8)) == 1100);
    REQUIRE(tsunamiScenario.getOriginalBathymetry(RealType(9), RealType(8)) == 1200);
}