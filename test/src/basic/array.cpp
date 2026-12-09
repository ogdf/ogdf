/** \file
 * \brief Tests for ogdf::Array.
 *
 * \author Max Ilsen
 *
 * \par License:
 * This file is part of the Open Graph Drawing Framework (OGDF).
 *
 * \par
 * Copyright (C)<br>
 * See README.md in the OGDF root directory for details.
 *
 * \par
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * Version 2 or 3 as published by the Free Software Foundation;
 * see the file LICENSE.txt included in the packaging of this file
 * for details.
 *
 * \par
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * \par
 * You should have received a copy of the GNU General Public
 * License along with this program; if not, see
 * http://www.gnu.org/copyleft/gpl.html
 */

#include <ogdf/basic/Array.h>
#include <ogdf/basic/basic.h>

#include <functional>
#include <string>

#include <testing.h>

template<typename T>
static void describeGrowAndShrink(const string& typeName, T a, T b) {
	describe("Array<" + typeName + ">", [&] {
		it("grows an empty array", [&] {
			Array<T> array;
			array.grow(3, a);
			AssertThat(array.size(), Equals(3));
			for (const T& x : array) {
				AssertThat(x, Equals(a));
			}
		});

		it("keeps elements when growing and shrinking", [&] {
			Array<T> array(2, 4, a);
			array.grow(2, b);
			AssertThat(array.low(), Equals(2));
			AssertThat(array.high(), Equals(6));
			AssertThat(array[4], Equals(a));
			AssertThat(array[5], Equals(b));

			array.grow(-3);
			AssertThat(array.size(), Equals(2));
			AssertThat(array.high(), Equals(3));
			AssertThat(array[2], Equals(a));
			AssertThat(array[3], Equals(a));
		});

		it("shrinks to zero elements with grow()", [&] {
			Array<T> array(1, 1, a);
			AssertThat(array.size(), Equals(1));
			array.grow(-1);
			AssertThat(array.size(), Equals(0));
			AssertThat(array.empty(), IsTrue());
			AssertThat(array.begin() == array.end(), IsTrue());
		});

		it("shrinks to zero elements with resize()", [&] {
			Array<T> array(0, 4, a);
			array.resize(0);
			AssertThat(array.size(), Equals(0));
			AssertThat(array.empty(), IsTrue());
		});

		it("grows again after shrinking to zero elements", [&] {
			Array<T> array(0, 2, a);
			array.resize(0);
			array.grow(2, b);
			AssertThat(array.size(), Equals(2));
			AssertThat(array[0], Equals(b));
			AssertThat(array[1], Equals(b));
		});

		it("copies an array that was shrunk to zero elements", [&] {
			Array<T> array(0, 2, a);
			array.resize(0);
			Array<T> copy(array);
			AssertThat(copy.size(), Equals(0));
			copy = array;
			AssertThat(copy.size(), Equals(0));
		});
	});
}

go_bandit([] {
	describe("Array", [] {
		int x = 1, y = 2;
		// trivially copyable: reallocated with realloc()
		describeGrowAndShrink<int>("int", 23, 42);
		describeGrowAndShrink<int*>("int*", &x, &y);
		// not trivially copyable: reallocated with malloc() and moved
		describeGrowAndShrink<std::string>("string", "foo", "bar");
	});
});
