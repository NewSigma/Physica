# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
add_compile_options(
    /WX
    /wd4068 # unknown pragma
    /wd4201 # nonstandard extension used: nameless struct/union
    /wd4242 # conversion from 'type1' to 'type2', possible loss of data
    /wd4244 # conversion from 'type1' to 'type2', possible loss of data
    /wd4251 # 'type' needs to have dll-interface to be used by clients
    /wd4267 # conversion from 'size_t' to 'type', possible loss of data
    /wd4275 # non dll-interface class used as base for dll-interface class
    /wd4305 # truncation from 'type1' to 'type2'
    /wd4310 # cast truncates constant value
    /wd4365 # conversion from 'type1' to 'type2', signed/unsigned mismatch
    /wd4459 # declaration of 'identifier' hides global declaration
    /wd4464 # relative include path contains '..'
    /wd4514 # unreferenced inline function has been removed
    /wd4623 # default constructor was implicitly defined as deleted
    /wd4625 # copy constructor was implicitly defined as deleted
    /wd4710 # function not inlined
    /wd4711 # function selected for inline expansion (also reported from STL headers)
    /wd4723 # potential divide by 0(LTCG false positive)
    /wd4724 # potential mod by 0(LTCG false positive)
    /wd4820 # 'N' bytes padding added after data member
    /wd4866 # compiler may not enforce left-to-right evaluation order for call to 'operator'
    /wd4868 # compiler may not enforce left-to-right evaluation order in a braced initializer list
    /wd4996 # deprecated declaration
    /wd5030 # attribute is not recognized
    /wd5045 # compiler will insert Spectre mitigation for memory load
    /wd5266 # 'const' qualifier on return type has no effect
)
