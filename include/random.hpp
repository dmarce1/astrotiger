#pragma once

#include <array>
#include <random>

double randomLogNormal(double mean = 1.0, double stddev = 1.0);
double random(double a, double b);
double rand1();
double rand1(std::mt19937_64 &engine);
double randomLog(double a, double b);
double randomNormal(double mean = 1.0, double stddev = 1.0);
std::array<double, 3> randomUnitVector3D();
std::array<double, 3> randomUnitVector3D(std::mt19937_64 &engine);
