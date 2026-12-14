<!--
This file is part of Physica.

SPDX-FileCopyrightText: 2024-2026 Weibo He
SPDX-License-Identifier: GFDL-1.3-no-invariants-or-later
-->

# Physica C++ Style Guide

If not explicitly specified in this document, the Google C++ Style Guide$^{[1]}$ shall be followed by default. For matters not addressed in either this document or [1], consistency with the existing majority of the code shall be maintained.

## C++ standard

No lower than C++23.

## Header file

It is specified that header files have the extension `.h` and source files have the extension `.cpp`.

`<>` are used for standard library and third-party library headers, while `""` are used for *Physica* headers.

### Header guard

All header files should use `#pragma once` to avoid multiple inclusions; the use of `#define` for this purpose is prohibited.

### Defining Functions in Header Files

A function may be defined at its declaration, including within a class declaration, only if the definition fits on a single line. Longer definitions shall be placed in the corresponding `.cpp` file, or, when they must stay in the header (templates, `constexpr` functions, etc.), outside the class declaration or in a separate `XxxImpl.h` included at the end of the header. This is stricter than [1], which allows definitions of up to about 10 lines.

## Scoping

### namespace

In the source file, use `using namespace` to avoid indentation and potential bugs$^{[2]}$

## Class

### Function prototype of `swap`

In practice, it turns out self-swap often leads to bugs. Referring to the `swap` function prototype in [3], it is further specified that `swap` must not perform a self-swap. That is, the general implementation of the `swap` function for any object `T` is as follows:

``` C++
void T::swap(T& obj) noexcept {  
    assert(this != &obj && "[Error]: Self swap is likely a bug");  
    /* Details */  
}
```

## Other C++ features

### Ref-qualified Member Functions

Prohibited. Use explicit object parameters instead.

### RTTI

Prohibited

### `auto`

In function definitions, it is recommended to use trailing return type declarations for return types longer than 4 characters.

## Naming

Template parameters: Encourage the use of abbreviated function templates to eliminate placeholders, for example:

``` C++
void good(std::same_as<bool> auto x) { ... }

template<std::same_as<bool> X>
void bad(X x) { ... }
```

### Physics and Mathematics

Physical and mathematical quantities are written as the quantity name followed by the symbol it carries in the referenced literature:

``` C++
T temperatureT;                          // T
T prevE, curE;                           // E
Tr repelU;                               // U
T couplingJ1, couplingJ2;                // J_1, J_2
MatrixND<T> hamiltonH;                   // H
T omegaW;                                // omega
Trv potentialV(const Vector auto& pos);  // V
```

When the plain name is unambiguous, the symbol may be dropped, e.g. `energy`, `force` and `momentum`.

## Formatting

### Function Calls

Use `std::ignore` to discard a return value. Do not use `(void)`.

### Namespace Formatting

Indent namespace contents. Avoid nesting namespaces more than 2 levels unless absolutely necessary.

## Numerical

Use FMA where possible.

## Reference

[1] Google C++ Style Guide; <https://google.github.io/styleguide/cppguide.html>  
[2] LLVM Coding Standards; <https://llvm.org/docs/CodingStandards.html>  
[3] Scott Meyers 著，侯捷 译. Effective C++：改善程序与设计的55个具体做法[M]. 北京: 电子工业出版社, 2011  
