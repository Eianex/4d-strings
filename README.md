<div align="center">

# The absolute shtuka

The "one thing" behind the new computer-checked proofs about whole numbers, explained for humans

<a href="https://github.com/Eianex/4d-strings/issues"><img alt="open debates" src="https://img.shields.io/github/issues/Eianex/4d-strings?label=open%20debates"></a>
<a href="https://github.com/Eianex/4d-strings/blob/main/LICENSE.md"><img alt="license: free for research" src="https://img.shields.io/badge/license-free%20for%20research-blue"></a>

</div>

---

## What this is about

In December 2026, Levent Alpöge released computer-checked proofs (in the Lean language) of 41 hard
statements about whole numbers, among them the abc conjecture and Mordell's conjecture (the latter proved
by other means by Gerd Faltings in 1983). Lean proofs of the Riemann hypothesis built on the same work
were announced afterwards. Alpöge said everything came from getting **one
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

Landing on 0 once is not the whole story. 12 = 2 × 2 × 3, so 2 divides 12 **twice**. The more times 2
divides a number, the smaller we say it looks on the 2-clock.

Two pieces of notation first:

- **Powers.** pᵏ means p multiplied by itself k times: 2² = 2 × 2 = 4, 3¹ = 3. And p⁰ = 1, because
  multiplying by no copies of p changes nothing.
- **Ordinary size.** |n| is n without its sign: |12| = |−12| = 12.

The smallness on the p-clock is measured by the **p-size** of a whole number n (not 0):

    |n|ₚ = 1 / pᵏ,   where k is how many times p divides n.

For 12:

- on the 2-clock, k = 2, so |12|₂ = 1/2² = 1/4;
- on the 3-clock, k = 1, so |12|₃ = 1/3;
- on any other clock, k = 0, so the p-size is 1/p⁰ = 1.

Now multiply all the sizes together, the ordinary one and one for every clock:

    12 × 1/4 × 1/3 × 1 × 1 × … = 1

The dots mean "and so on for every prime". Only a few factors differ from 1, so this is really an
ordinary finite product.

This is not luck. For every whole number n other than 0:

    |n| × |n|₂ × |n|₃ × |n|₅ × |n|₇ × … = 1

This is called the **product formula**. The reason is that the clock sizes take apart exactly the
primes the number is built from, and the ordinary size puts them back. Everything below follows from this
one line.

## 3. The rule: looking like zero is never free

Here is the product formula in a more useful form. Call the primes that divide n its **vanishing clocks**.
The product formula says that the ordinary size is exactly what the clocks take away:
|n| = 2ᵏ × 3ʲ × …, with one factor for each vanishing clock. Each such factor is at least the prime
itself (pᵏ ≥ p when k ≥ 1). So:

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

**The rule for tables.** For any table whose determinant is not 0, each direction lost on the p-clock
costs p (the sign ^ means "to the power", so 3^(corank₃ A) is 3 multiplied by itself corank₃ A times):

    price = 2^(corank₂ A) × 3^(corank₃ A) × 5^(corank₅ A) × …
    price ≤ |det A|

(If the determinant were 0, the table would lose a direction on every clock and the price would be
endless.)

In the example: price = 2⁰ × 3¹ × 5⁰ × … = 3, and budget = |det A| = 3. So 3 ≤ 3: the price uses up the
budget exactly.

**Why it holds.** If the table loses k directions on the p-clock, then p divides the determinant at least
k times. The reason: by adding and subtracting whole rows (which does not change the determinant) you
can make k rows that land entirely on 0 of the p-clock, so every entry in them is divisible by p, and
each such row puts one factor p into the determinant. So pᵏ divides det A for every p, and then the whole price divides det A. That is section 3 again,
applied to the whole number det A.

## 5. A budget you can read off directly

The determinant involves subtractions, so it can be hard to estimate. There is a simpler upper bound, the
**permanent**. Write |A| for the table with the sign removed from every entry. For bigger tables the
determinant is a sum of products (one entry from each row and each column), some added and some
subtracted. The permanent of |A| adds them all. For 2 × 2:

    perm |A| = |a| × |d| + |b| × |c|

For our table, perm |A| = 2 × 2 + 1 × 1 = 5. Dropping the minus signs can only make things bigger (for example
|x − y| ≤ |x| + |y|), so the full chain is

    price ≤ |det A| ≤ perm |A|
      3   ≤    3    ≤    5

Mathematicians often take logarithms of everything. The logarithm turns a product into a sum
(log(x × y) = log x + log y). In that form the price becomes a sum over primes:

    corank₂ A × log 2 + corank₃ A × log 3 + corank₅ A × log 5 + …  ≤  log |det A|  ≤  log perm |A|

In our reading, this chain is the inequality at the centre of the released code. We proved it
for square tables of any size with the Lean proof checker. We also proved stronger versions for the specialists (links at the end).

## 6. Why it needs a new kind of object

To use the rule on a hard problem, you need one object that you can look at on **every clock at once**,
plus the ordinary numbers (no clock), keeping all the views consistent, as the product formula does for a single
number. Most of the released code builds exactly that, and the next section describes it.

There is also a twist. On the p-clock there is a natural operation on the hours: raise every hour to the
power p. On the 3-clock:

    0³ = 0,   1³ = 1,   2³ = 8 ≡ 2  (mod 3)

Every hour comes back to itself. This is Fermat's little theorem, xᵖ ≡ x (mod p). On the hours themselves the twist changes nothing, but on more complicated objects built on top of a clock
(for example clocks with p² or p³ hours, or tables of hours) it does move things. A real *shtuka*, the
object Vladimir Drinfeld invented in the 1970s, is an object together with a way to compare it with its
own twisted copy. In the released code, building everything clock by clock gives that comparison
automatically.

## 7. So what exactly is the absolute shtuka?

This is the "thing" itself. In the released code almost every definition has its name replaced by a
meaningless string of letters and digits, so there is no official name yet. We use **absolute shtuka**
for it. Here is what it is, in our reading of the code.

### The four ingredients

An absolute shtuka is one object made of four pieces that always come together:

1. **The object.** Something built from whole numbers, like the tables of section 4.
2. **Its views on every clock at once.** For each prime p, the same object read on the p-clock. These
   views are built directly from the clock's hours, so the twist of section 6 leaves them in place.
3. **Sizes.** A real number (an ordinary number on the number line, like −0.7 or 2.5) for each part of
   the object, measured on the ordinary numbers (no clock).
4. **The rule tying them together.** Whatever the object loses on the p-clock costs log p per lost
   direction, and the total can never exceed the budget:

       corank₂ × log 2 + corank₃ × log 3 + corank₅ × log 5 + …  ≤  budget

   Here log is the logarithm, which turns products into sums, as in section 5, and the budget plays the
   role of log |det A| for a table.

Pieces 1, 2 and 4 already appeared in sections 3 to 5. What is new is piece 3. The code assumes the rule for
a simple starting collection of objects. Then it uses the bell curve to turn that collection into a clean
one, where all sizes behave like lengths and angles.

### The bell curve, with dice

Roll one die. Each of the six results 1, 2, 3, 4, 5, 6 has the same chance, 1/6. A bar chart of the chances
is flat.

Now roll two dice and add them. The dice are **independent**: what one shows tells you nothing about the
other. There are 6 × 6 = 36 equally likely outcomes. A total of 2 happens only one way (1 + 1), but a total
of 7 happens six ways (1 + 6, 2 + 5, 3 + 4, 4 + 3, 5 + 2, 6 + 1). So 7 has chance 6/36 = 1/6, and 2 has
chance 1/36. The chart is now a triangle, peaked in the middle.

Add ten dice, a hundred dice, a thousand dice, and the chart gets closer and closer to one smooth shape: a
symmetric hill called the **bell curve**, or **Gaussian** (after Gauss). The shape the chart approaches as
the number of dice grows without end is called the **limit**. This is the **central limit theorem**: add up
many independent random pieces, each one small, and the total ends up shaped like a bell, whatever the
pieces looked like. There are two conditions: first subtract each piece's average, and each piece's
spread must be finite.

**Spread** is the typical distance of a result from its average. For independent pieces the squares of
the spreads add up, like the sides of a right triangle (Pythagoras). For example, spreads 3 and 4 give a
total spread of 5, because 3² + 4² = 9 + 16 = 25 = 5².

To compare totals of different lengths, mathematicians multiply each piece by a **weight** before adding.
Call the weights w₁, w₂, …, wₙ (the small number just labels the first, second, …, n-th piece). They
must follow two rules:

- **The squares add up to 1:**

      w₁² + w₂² + … + wₙ² = 1

  By Pythagoras, this keeps the total spread equal to the spread of a single piece. For example, take 100
  pieces with weight 1/√100 each. Here √ is the square root: √100 = 10, because 10 × 10 = 100. So each
  weight is 1/10, and 100 × (1/10)² = 100 × 1/100 = 1. ✓
- **The largest weight shrinks towards 0** as more pieces are added. If one piece kept a big weight, say
  0.9, its own shape would still show in the total.

The important point is what the bell curve **forgets**. After the limit, only two kinds of numbers are
left. One is the spread of each total. The other is the **correlation** of each pair of totals: a number
between −1 and 1 that says how much two totals rise and fall together. Correlation works like the
cosine of an angle between them: 1 means the same direction, and 0 means a right angle. Everything else
about the pieces is washed out.

### How the code builds the absolute shtuka

The code uses the dice trick on whole mathematical objects:

1. Start from **any** collection of whole-number objects that satisfies the rule of section 5, plus a
   few bookkeeping rules.
2. Replace every object by a weighted sum of many independent copies of itself, with weights that
   follow the two rules above.
3. Take the limit, as with more and more dice.

Two things survive the limit:

- **The rule**, because the construction carries it into the limit (the code proves this step).
- **The spreads and correlations**, the lengths and angles between objects, which is exactly what the
  bell curve keeps.

Everything accidental washes out. What is left is a clean collection in which every pair of objects
behaves exactly like a pair of bell-curve totals. The views on all the clocks are still recorded, and the
rule holds for all of it at once. That limit object is the absolute shtuka.

### Its sizes, defined backwards

The code never writes a formula for the sizes (piece 3). It defines them the other way round. A size is
**any** way of giving each part a real number with three properties:

- it adds up correctly: two parts side by side have the sum of their sizes;
- it does not change when parts are renamed;
- it respects every constraint, including the clock rule.

A standard theorem gives such a size as long as the constraints never contradict each other. That is
checked by a counting trick. Suppose some mix of constraints gave a contradiction worth an amount c,
bigger than 0. Taking k copies would make it worth k × c. But counting shows it can only grow about as
fast as log k, which grows much more slowly than k × c. For large k the two cannot both hold, so no
contradiction exists.

In our reading, this size plays the role of the *degree* in a branch of number theory called Arakelov
geometry. The closest standard way to keep every clock and the ordinary numbers together in one package
is the **adeles**. They also use the finer clocks with p², p³, … hours for each prime p.

### In one sentence

> The absolute shtuka is a whole-number object seen on every prime clock at once, plus real sizes,
> obtained as a bell-curve limit so that the rule "what you lose on the clocks costs at most the budget"
> holds for everything at the same time.

How sure are we? The four ingredients and the bell-curve construction are **read off the code**, and we
checked the bell-curve mechanism numerically. In the code the rule is an assumption. We **proved** its
table version with the Lean proof checker. That this is what Alpöge means by the name is **our reading**.

## 8. How the rule attacks the famous problems

**abc.** Let a + b = c with a, b and c positive whole numbers that share no prime factor. Multiply together the
distinct primes that appear in a, b or c, each counted once. The result is called the **radical**, rad(abc).
Example:

    1 + 8 = 9,   8 = 2 × 2 × 2,   9 = 3 × 3,   so rad(1 × 8 × 9) = 2 × 3 = 6

Here c = 9 is bigger than the radical, 6. That happens because two primes (2 and 3) repeat many times.
The abc conjecture says it cannot go much further: pick any small positive number ε (the Greek letter
epsilon), say 0.01. Then there is a fixed number K, depending only on ε, such that always

    c ≤ K × rad(abc)^(1 + ε)

In clock language, the radical is the price: the list of clocks where a, b or c vanish. Section 3 says the
price is at most the size, which is easy. abc turns this round: the size c cannot be much bigger than the
price. A few clocks cannot hold that much vanishing.

**Riemann hypothesis.** It is about the zeta function, which packs all the primes into one formula. Here s
is a number you choose, and 2⁻ˢ means 1/2ˢ:

    ζ(s) = 1 + 1/2ˢ + 1/3ˢ + 1/4ˢ + … = 1/(1 − 2⁻ˢ) × 1/(1 − 3⁻ˢ) × 1/(1 − 5⁻ˢ) × …

The second equality holds because every whole number is a product of primes in exactly one way. The sum
only adds up to a finite number when s is bigger than 1. Mathematicians extend ζ(s) beyond that, also to
complex numbers s, and the hypothesis says that all its nontrivial zeros have real part exactly ½.
Equivalently, the primes are spread as evenly as they possibly could be. Here the rule is used with the
unknown on the size side: the sizes built from the primes cannot be bigger than the budget allows.

## 9. What is solid and what is not

- **Checked by computer here:** the product formula and the price ≤ |det| ≤ permanent chain for square
  tables (sections 2 to 5), plus stronger versions for specialists.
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
