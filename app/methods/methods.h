// Last modified: 15 December 2026
// app/methods/methods.h: the methods the app hosts. Adding a method: write a
// class that implements Method (cloth methods derive from ClothMethod), add a
// Make function here and a line in MakeMethods() in main.cpp.
#pragma once

#include "../method.h"
#include <memory>

std::unique_ptr<Method> MakeExplicitEuler();
std::unique_ptr<Method> MakeVerlet();
std::unique_ptr<Method> MakeImplicitEuler();
std::unique_ptr<Method> MakePbd();
