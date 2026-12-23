// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Core
 * \brief Helper class to create (named and comparable) tagged types
 */
#ifndef DUMUX_COMMON_TAG_HH
#define DUMUX_COMMON_TAG_HH

#include <sstream>
#include <ostream>
#include <string>
#include <type_traits>
#include <dune/common/classname.hh>

namespace Dumux::Utility {

/*!
 * \ingroup Core
 * \brief Helper class to create (named and comparable) tagged types
 * Tags any given type. The tagged type is equality comparable and can be written to streams.
 * A custom name can be provided by implementing the `name()` member function.
 */
template<class T>
struct Tag {};

//! Tags are equality comparable and return true if the tagged types are equal
template<class T1, class T2>
inline constexpr bool operator==(Tag<T1>, Tag<T2>)
{ return std::is_same_v<T1, T2>; }

//! Write the class name of the tagged type: t.name() if it exists, otherwise Dune::className without namespaces
template<class T>
    requires std::is_base_of_v<Tag<T>, T>
std::ostream& operator<<(std::ostream& os, const T& t)
{
    if constexpr (requires { t.name(); })
        os << t.name();
    else
    {
        const auto fullName = Dune::className<T>();

        // strip all namespace qualifiers
        const auto pos = fullName.rfind("::");
        const auto name = pos != std::string::npos ? fullName.substr(pos+2) : fullName;

        os << name;
    }

    return os;
}

} // end namespace Dumux::Utility

#endif
