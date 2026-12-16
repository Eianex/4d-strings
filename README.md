<div align="center">

# The absolute shtuka

The "one thing" behind the new computer-checked proofs about whole numbers, explained for humans

<a href="https://github.com/Eianex/4d-strings/issues"><img alt="open debates" src="https://img.shields.io/github/issues/Eianex/4d-strings?label=open%20debates"></a>
<a href="https://github.com/Eianex/4d-strings/blob/main/LICENSE.md"><img alt="license: free for research" src="https://img.shields.io/badge/license-free%20for%20research-blue"></a>

</div>

---

## What this is about

In December 2026, Levent Alpöge released computer-checked proofs (in the Lean language) of 41 hard
statements about whole numbers, among them the abc conjecture and Mordell's conjecture. Lean proofs of the
Riemann hypothesis built on the same work followed. Alpöge said everything came from getting **one
definition** right, which he called the "absolute shtuka". *Shtuka* is Russian for "thing". The definition
itself was not explained.

We read the released code to find that one thing. Below is what we found. Every formula is written out
in words first and then tried on small numbers. It is **our reading** of the code, not an official
explanation.

## 1. Every number can be seen through many clocks

Take a clock with 3 hours instead of 12. Counting on it goes 0, 1, 2, 0, 1, 2, … So 9 lands on 0 and 8 lands
on 2. Mathematicians write this as

    8 ≡ 2  (mod 3)

Read it as "8 and 2 land on the same hour of the 3-hour clock". The sign ≡ means "same hour", and "mod 3"
names the clock. It holds because 8 − 2 = 6 is a whole number of turns of the clock: 6 = 2 × 3.

There is one such clock for every prime number p (2, 3, 5, 7, …). Each clock is a different **view** of
the same number. Take 12:

| clock p | 12 lands on | why |
|---|---|---|
| 2 | 0 | 12 = 2 × 6 + 0 |
| 3 | 0 | 12 = 3 × 4 + 0 |
| 5 | 2 | 12 = 5 × 2 + 2 |
| 7 | 5 | 12 = 7 × 1 + 5 |

A number lands on 0 on the p-clock exactly when p divides it.

## 2. How "small" a number looks on each clock

Landing on 0 once is not the whole story. 12 = 2 × 2 × 3, so 2 divides 12 **twice**. We say 12 looks small
on the 2-clock, and smaller the more times 2 divides it. This is measured by the **p-size** of a number n:

    |n|ₚ = 1 / pᵏ,   where k is how many times p divides n.

For 12:

- on the 2-clock, k = 2, so |12|₂ = 1/2² = 1/4;
- on the 3-clock, k = 1, so |12|₃ = 1/3;
- on any other clock, k = 0, so the p-size is 1/p⁰ = 1.

The ordinary size is written |12| = 12. Now multiply all the sizes together, the ordinary one and one
for every clock:

    12 × 1/4 × 1/3 × 1 × 1 × … = 1

This is not luck. For every whole number n other than 0:

    |n| × |n|₂ × |n|₃ × |n|₅ × |n|₇ × … = 1

This is called the **product formula**. The reason is that the clock sizes take apart exactly the
primes the number is built from, and the ordinary size puts them back. Everything below follows from this
one line.

## 3. The rule: looking like zero is never free

Here is the product formula in a more useful form. Call the primes that divide n its **vanishing clocks**.
On a vanishing clock n is "small", and on the others it is normal. So:

> **price** = the vanishing clocks multiplied together,
> **budget** = the ordinary size |n|,
>
>     price ≤ budget

For example, a number that vanishes on the clocks 2, 3, 5 and 7 has price 2 × 3 × 5 × 7 = 210, so it is at
least 210. Why? Each of those primes divides n, so their product divides n. And a nonzero whole number
can't be smaller than one of its divisors.

For a single number this is easy. The power comes from using the same rule for bigger objects.

## 4. The same rule for tables of numbers

Take a table of whole numbers (a **matrix**):

    A =  2  1
         1  2

**Its size (the determinant).** For a 2 × 2 table with rows (a, b) and (c, d), the determinant is

    det A = a × d − b × c

Here det A = 2 × 2 − 1 × 1 = 4 − 1 = 3. It is the area of the parallelogram spanned by the two rows. If the
rows point in the same direction, the area is 0.

**Its view on a clock.** On the 3-clock, 2 is the same hour as −1 (because 2 − (−1) = 3). So the table
becomes

    A on the 3-clock =  −1   1
                         1  −1

The second row is minus the first. The two directions have **collapsed into one**. The number of
independent directions that survive is called the **rank**: rank 2 on the ordinary line, rank 1 on the
3-clock. The number of directions lost is the **corank**:

    corank₃ A = 2 − 1 = 1

On every other clock nothing collapses. For example, on the 2-clock the table is (0, 1 / 1, 0), whose two
rows still point in different directions.

**The rule for tables.** Each direction lost on the p-clock costs p:

    price = 2^(corank₂ A) × 3^(corank₃ A) × 5^(corank₅ A) × …
    price ≤ |det A|

In the example: price = 2⁰ × 3¹ × 5⁰ × … = 3, and budget = |det A| = 3. So 3 ≤ 3: the price uses up the
budget exactly.

**Why it holds.** If the table loses k directions on the p-clock, then p divides the determinant at least
k times. So pᵏ divides det A for every p, and then the whole price divides det A. That is section 3 again,
applied to the whole number det A.

## 5. A budget you can read off directly

The determinant involves subtractions, so it can be hard to estimate. There is a simpler upper bound, the
**permanent**: the same formula with every minus sign turned into a plus and every entry replaced by its
size. For 2 × 2:

    perm |A| = |a| × |d| + |b| × |c|

For our table, perm |A| = 2 × 2 + 1 × 1 = 5. Dropping the minus signs can only make things bigger, so the
full chain is

    price ≤ |det A| ≤ perm |A|
      3   ≤    3    ≤    5

Mathematicians often take logarithms of everything. The logarithm turns a product into a sum
(log(x × y) = log x + log y). In that form the price becomes a sum over primes:

    corank₂ A × log 2 + corank₃ A × log 3 + corank₅ A × log 5 + …  ≤  log |det A|  ≤  log perm |A|

This chain is the inequality at the centre of the released code. We proved it
for square tables of any size with the Lean proof checker. We also proved it for tables that are not square,
and added one more budget at the right-hand end, cruder but even easier to compute (it uses entropy, a
measure of how spread out the entries are).

## 6. Why it needs a new kind of object

To use the rule on a hard problem, you need one object that you can look at on **every clock at once**,
plus the ordinary ruler, keeping all the views consistent, as the product formula does for a single
number. Most of the released code builds exactly that.

There is also a twist. On the p-clock there is a natural shuffle of the hours: raise every hour to the power
p. On the 3-clock:

    0³ = 0,   1³ = 1,   2³ = 8 ≡ 2  (mod 3)

Every hour comes back to itself. This is Fermat's little theorem, xᵖ ≡ x (mod p). For whole numbers the
shuffle does nothing, but for more complicated objects built on top of a clock it moves things around. A
real *shtuka*, the object Vladimir Drinfeld invented in the 1970s, is a pattern that still fits together
after this twist. In the code, the "survives the twist" property comes for free once everything is built
clock by clock.

## 7. How the rule attacks the famous problems

**abc.** Let a + b = c with a, b and c whole numbers that share no prime factor. Multiply together the
distinct primes that appear in a, b or c, each counted once. The result is called the **radical**, rad(abc).
Example:

    1 + 8 = 9,   8 = 2 × 2 × 2,   9 = 3 × 3,   so rad(1 × 8 × 9) = 2 × 3 = 6

Here c = 9 is bigger than the radical, 6. That only happens because a few primes repeat a lot. The abc
conjecture says it cannot go much further: for every small margin ε > 0 there is a constant K with

    c ≤ K × rad(abc)^(1 + ε)

In clock language, a, b and c vanish many times on a few clocks (the price), while c is the budget. The rule
says the price cannot run away.

**Riemann hypothesis.** It is about the zeta function, which packs all the primes into one formula:

    ζ(s) = 1 + 1/2ˢ + 1/3ˢ + 1/4ˢ + … = 1/(1 − 2⁻ˢ) × 1/(1 − 3⁻ˢ) × 1/(1 − 5⁻ˢ) × …

The second equality holds because every whole number is a product of primes in exactly one way. The
hypothesis says where ζ(s) can be zero. Equivalently, it says that sums over the primes cannot hide too
much. Here the rule runs the other way round: the unknown is on the budget side.

## 8. What is solid and what is not

- **Checked by computer here:** the product formula, the price ≤ |det| ≤ permanent chain for square tables,
  and its stronger forms for tables that are not square (sections 2 to 5).
- **Our reading:** that this rule is the "one thing" behind all the released proofs. We read the code, but
  we have not compiled it, because it needs hours on a large machine.
- **Unknown:** whether the author's real definition is this object, something underneath it, or something
  else. The paper with the definition has not been published.

**For specialists:** [`notes/math/absolute-shtuka.md`](notes/math/absolute-shtuka.md) is the technical
summary, and the Lean proofs are in [`lean/FourDStrings/Math/`](lean/FourDStrings/Math/).

---

## Collaborate

Pick a result, reproduce it or try to break it. A useful challenge identifies the
assumption that fails and gives a calculation someone else can repeat. 

[Contribution guide](https://github.com/Eianex/4d-strings/blob/main/CONTRIBUTING.md) ·
[Open issues](https://github.com/Eianex/4d-strings/issues) ·
[How results are reviewed](https://github.com/Eianex/4d-strings/blob/main/docs/RESULTS.md)

## How to cite

Credit [**4d-strings, by Eianex**](https://github.com/Eianex/4d-strings) when using
the code, text, data, figures or proofs. Include the DOI once published in
[CITATION.cff](https://github.com/Eianex/4d-strings/blob/main/CITATION.cff).
GitHub's **Cite this repository** button provides the citation.

## License

[Terms of use](https://github.com/Eianex/4d-strings/blob/main/LICENSE.md) ·
[Contributor agreement](https://github.com/Eianex/4d-strings/blob/main/CLA.md)
