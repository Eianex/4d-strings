<div align="center">

# 4D Strings · Matemáticas

Estructuras matemáticas para la construcción 26 → 10 → 4

<a href="https://github.com/Eianex/4d-strings/issues"><img alt="open debates" src="https://img.shields.io/github/issues/Eianex/4d-strings?label=open%20debates"></a>
<a href="https://github.com/Eianex/4d-strings/blob/main/LICENSE.md"><img alt="license: free for research" src="https://img.shields.io/badge/license-free%20for%20research-blue"></a>

</div>

---

## La pregunta central del proyecto · 26 → 10 → 4

**¿Puede una misma ley cuántica organizar 24 vibraciones mediante los primos 2 y 3 y explicar por qué solo dos se manifiestan como direcciones transversales del espacio?** Llamamos provisionalmente *cuerda de ciclos 2 × 3* a la construcción que buscamos.

D cuenta las dimensiones del espacio-tiempo. Al describir una cuerda por sus vibraciones físicas quedan D − 2 direcciones transversales. De ahí el 2 que sumamos al final. Las energías se expresan en unidades del primer modo entero, en un sentido de propagación.

**Paso 1 · Cuerda bosónica**

**D = 2 + 24 ÷ 1 = 26**

El primer modo cuesta 1. Cada vibración transversal aporta −1/24 al vacío. Hacen falta 24 para compensarlo.

**Paso 2 · Introducimos el 2 en la supercuerda**

**D = 2 + 24 ÷ (1 + 2) = 10**

El primer modo del sector antiperiódico cuesta 1/2. Al −1/24 se añade −1/48. Ocho veces esa suma compensan el medio. La teoría completa incorpora fermiones del espacio-tiempo a través del sector periódico.

**Paso 3 · Hacemos actuar el 3 sobre el conjunto anterior**

**D = 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4**

La hipótesis pide una primera excitación de 1/6 y un aporte por bloque de −1/24 − 1/48 − 1/72 − 1/144 = −1/12. Dos bloques compensan el sexto. Los dos primeros pasos reproducen dimensiones críticas conocidas. **En el tercero falta derivar qué convierte cada bloque en una dirección macroscópica.**

### Qué estamos construyendo

1. Obtener la energía del vacío y las excitaciones de 1/3 y 1/6 con las mismas reglas. Comparar ciclos de permutación y campos bosónicos y fermiónicos con condiciones de contorno distintas.
2. Identificar los estados físicos que sobreviven, sus cargas, espín e interacciones. Explicar por qué hay dos traslaciones transversales con momento continuo y comprobar el gravitón.
3. En esa misma teoría, conectar los cuatro planos intercambiables con materia quiral, las familias observadas y posibles partículas nuevas. Distinguir lo predicho de lo elegido.

[Plan de construcción y cuentas paso a paso](CONSTRUCCION.md) · [Instrucciones de trabajo](AGENTS.md)

## Archivo matemático · The absolute shtuka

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

## 8. The shtuka at work

### The abc conjecture

Let a + b = c with a, b and c positive whole numbers that share no prime factor. Multiply together the
distinct primes that appear in a, b or c, each counted once. The result is called the **radical**, rad(abc).
Example:

    1 + 8 = 9,   8 = 2 × 2 × 2,   9 = 3 × 3,   so rad(1 × 8 × 9) = 2 × 3 = 6

Here c = 9 is bigger than the radical, 6. That happens because two primes (2 and 3) repeat many times. The
record example is

    2 + 3¹⁰ × 109 = 23⁵,   that is,   2 + 6 436 341 = 6 436 343

Its radical is 2 × 3 × 109 × 23 = 15 042, so c is about 428 times the radical. The abc conjecture says it
cannot go much further: pick any small positive number ε (the Greek letter epsilon), say 0.01. Then there is
a fixed number K, depending only on ε, such that always

    c ≤ K × rad(abc)^(1 + ε)

In clock language, the radical is the price: the list of clocks where a, b or c vanish. Section 3 says the
price is at most the size, which is easy. abc turns this round: the size c cannot be much bigger than the
price. A few clocks cannot hold that much vanishing.

The rest of this section shows, in three steps, how the pieces of sections 1 to 7 are used to attack it.

### Step 1. The rule alone already proves something

The rule of section 3 in its purest form says that a whole number that is not 0 is at least 1 in size. It
sounds empty, but here is what it gives.

**Question:** how close can a fraction p/q get to √2? The best fraction with small numbers is
99/70 = 1.4142857…, while √2 = 1.4142136…

Look at the whole number p² − 2q². It is never 0, because √2 is not a fraction. So its size is at least 1.
For 99/70 it is 99² − 2 × 70² = 9801 − 9800 = 1. Now split it into two factors:

    p² − 2q² = (p − q√2) × (p + q√2)

The second factor is large, about 2.83 × q. The product is at least 1 in size, so the first factor cannot
be very small. Dividing by q turns this into a statement about the distance between p/q and √2:

    |√2 − p/q| ≥ 1 / (q² × (p/q + √2)) ≈ 1 / (2.83 × q²)

For q = 70 the bound is 1/13 860 ≈ 0.0000722. The true distance is 0.0000721. Without computing √2 at all,
we know how close any fraction can get to it, just from "a nonzero whole number is at least 1". This is
Liouville's theorem, the ancestor of everything below.

### Step 2. Every piece at work, for polynomials, where it is easy

For polynomials there is an exact version of abc, and its proof shows every piece of the shtuka at work.

**The clocks of polynomials.** For a polynomial, every root r plays the role of a prime clock. The polynomial
vanishes at r exactly when (x − r) divides it, just as a number lands on 0 on the p-clock exactly when p
divides it. A double root is like dividing twice.

**The statement (Mason–Stothers theorem).** If a + b = c are polynomials with no common root, then

    degree of c ≤ N − 1,   where N is the number of distinct roots of a × b × c

Example:

    a = x²,   b = 2x + 1,   c = x² + 2x + 1 = (x + 1)²

The distinct roots of a, b and c are 0, −1/2 and −1, so N = 3, and indeed degree of c = 2 ≤ 3 − 1.

**The proof is price ≤ budget, with one helper object.** Let a′ be the derivative of a (the slope
polynomial: the derivative of x² is 2x, of 2x + 1 it is 2). Build

    W = a × b′ − a′ × b

In the example, W = x² × 2 − 2x × (2x + 1) = −2x² − 2x = −2x(x + 1).

- **W is not zero.** If it were, b would be a fixed multiple of a, and they would share their roots.
- **The price.** Every repeated root of a, b or c also divides W, one time fewer than it repeats. In the
  example, a = x² has 0 twice, and x divides W. c = (x + 1)² has −1 twice, and x + 1 divides W. This works
  for c too because W can also be written as a × c′ − a′ × c (substitute c = a + b and the extra terms
  cancel).
- **The budget.** The degree of W is at most degree of a + degree of b − 1. Here, 2 + 1 − 1 = 2.
- Since W is not zero, the price cannot exceed the budget. Rearranging the count gives degree of c ≤ N − 1.

Every piece has a job: the clocks (the roots) say where you pay, the derivative is the one object that sees
all the clocks at once and inherits every repeated root, the degree is the budget, and "looking like zero is
never free" closes the proof.

### Step 3. Why whole numbers need the shtuka

Try the same with whole numbers: 1 + 8 = 9 has radical 6, and 9 > 6. The clean version fails, which is why
abc for whole numbers needs the margin ε and the constant K.

**The hidden obstacle: whole numbers have no derivative.** There is no "3′". Without a derivative there is no
W, and the five-line proof falls apart. That is what made abc hard for forty years.

**The Fermat twist acts as a derivative, one for each clock.** Since xᵖ and x land on the same hour of the
p-clock (section 6), their difference is divisible by p, so

    δₚ(x) = (x − xᵖ) / p

is always a whole number. For x = 2 and p = 3: (2 − 8)/3 = −2. This is an arithmetic derivative: it measures
how a number changes when it is twisted on the p-clock, as the derivative measures how a polynomial changes.
(It is known as Buium's p-derivation.)

These derivatives come for free from the **Witt coordinates** of a number, which write a number on the
p-clock together with its twists. For a whole number z they are X₀, X₁, X₂, …, defined by

    z = X₀
    z = X₀ᵖ + p × X₁
    z = X₀^(p²) + p × X₁ᵖ + p² × X₂
    …

For z = 7 and p = 3: X₀ = 7, and from 7 = 7³ + 3 × X₁ we get X₁ = (7 − 343)/3 = −112. The second Witt
coordinate X₁ = (z − zᵖ)/p is exactly the Fermat derivative. The later coordinates are "derivatives of
derivatives".

The problem is that each clock has its own derivative, living on its own clock. The absolute shtuka is the
object that brings them all together, with the twist, under a single budget that all of them must respect,
as W did for polynomials.

### The amplifier: why the loss does not grow

With whole numbers, every honest estimate of the budget leaves a small leftover: bounding how many terms
there are, rounding, passing from one clock to another. So the rule comes out as

    price ≤ budget + loss

In these proofs the loss is the **logarithm of a count**: how many terms the helper object has, or how many
configurations must be counted. That is the arithmetic reason it does not grow like the rest:

- price and budget are **sums** over the object: make the object k times bigger and they are multiplied
  by k;
- the loss is log(count): make the object k times bigger and the count is multiplied by k, but its
  logarithm only **adds** log k, because log(k × n) = log k + log n.

With numbers: if the object has 10 terms, the loss is log 10 ≈ 2.3. With k = 100 copies there are 1000 terms,
and the loss is log 1000 ≈ 6.9. It went up by about 4.6, while price and budget were multiplied by 100.

The rule is used **once**, on one big object made of all the copies. It is not used once per copy: that would
pay the loss k times and gain nothing.

In abc, the "copies" are not copies of a, b, c themselves. They come from the helper table: the table built
from all the products aⁱ × bʲ with i + j up to k. Making k bigger makes the object bigger:

| k | price and budget (grow like k²) | loss (grows like k × log k) | loss as a share |
|---|---|---|---|
| 10 | 100 | 23 | 23 % |
| 100 | 10 000 | 460 | 4.6 % |
| 1000 | 1 000 000 | 6 900 | 0.69 % |

Divide everything by k² and the loss is a share of about (log k)/k of the whole. It can be made as small as
you like by raising k, but it never reaches zero at any finite k.

The bell curve of section 7 is what makes this work for whole numbers. Copying only helps if the sizes of
the copies add up exactly. When objects are combined, cross terms appear (as 2xy in (x + y)² = x² + y² + 2xy),
and if they are not controlled the loss grows as fast as the price and the trick fails. Independent copies
have correlation 0, so the cross terms average out and the sizes add like Pythagoras.

### How abc comes out

Written with logarithms, abc says

    log c ≤ (1 + ε) × log rad(abc) + log K

and each piece now has a concrete origin:

- **log c ≤ log rad** is the clean inequality, price ≤ budget, which would hold if the loss were zero.
- **ε × log rad** is the loss left as a share, about (log k)/k. To keep it below ε you fix a large enough k.
- **log K** is the fixed cost of building the table at that k. The smaller ε you ask for, the larger k must
  be, and the larger K comes out. That is why K depends on ε.
- **ε = 0 cannot be reached.** It would need an infinite k at an infinite cost. The examples confirm it:
  in 1 + 8 = 9 and in the record above, c is bigger than the radical.

This scheme is a century old. Thue, Siegel and Roth used it to approximate numbers like √2 by fractions,
and Bombieri and Vojta used it for more general equations. Ridout and Schmidt brought prime clocks into it,
but with a condition: the list of primes is fixed in advance, and the constants depend on that list. abc
needs more. The primes that matter are those dividing a, b and c, they are not known in advance, and one
constant K has to work whatever primes appear.

### How the code gets one constant for every prime

The released code reaches this through one lemma about when Witt coordinates vanish. It is the point most of
the abc-type proofs pass through. It does not say "for every prime". It says something weaker and sharper:
**there is a good prime p**, and every constant depends only on the complexity k of the problem, never on
the prime. For abc, one prime is enough.

1. **Weights that make the twist free.** The code gives the Witt coordinate Xⱼ the weight p^(j+1−n), where
   n is the number of coordinates used. With these weights the Fermat twist (raising to the power p^(n−1))
   has weight exactly 1, whatever p is. Twisting costs nothing, and a big prime does not "weigh" more than a
   small one.
2. **The prime drops out of the counts.** The price is measured by counting how many polynomials have weight
   below some limit N. That number grows with p, but the code always divides by the total. Example with one
   variable, two Witt coordinates and N = 60:

   | p | polynomials with weight < N | with weight < N/2 | share |
   |---|---|---|---|
   | 3 | 5 490 | 1 395 | 0.2541 |
   | 5 | 9 150 | 2 325 | 0.2541 |
   | 101 | 184 830 | 46 965 | 0.2541 |

   The counts grow in proportion to p, so the share is the same for every prime. Because the shares do not
   depend on p, they can be compared with a model that has no prime in it, fixed from k **before** the
   prime is chosen. They agree with it up to an error of at most 1/k at every large enough prime. That is why
   the constants depend only on k.
3. **The vanishing step.** In the code the rule takes the usual form, with the loss 1/k:

       price + 1/k ≤ budget

   When it holds, a helper polynomial, twisted by Fermat, **vanishes** at the Witt point of z. For a whole
   number this means something concrete: f(z), twisted, vanishes on the p-clock exactly when p divides f(z).
   This is the exact counterpart of W for polynomials.
4. **Choosing the prime.** The code takes a finite list of candidate primes and discards two kinds: those
   that divide a given number M (at most 2 × log M of them) and the "bad" ones, where the error of item 2
   fails. The list is longer than everything discarded, so at least one good prime p, not dividing M,
   always survives.

The abc proof then works by contradiction:

1. Assume abc fails: the radical is small, log rad(abc) ≤ (1 − 1/j) × log c. The parts of a, b and c made of
   repeated primes are the budget.
2. Build the helper object from X_b × (X_a + X_b). Since a + b = c, this is b × c.
3. Ask the lemma for a good prime with M = b × c. It returns a prime p that does **not** divide b × c.
4. The vanishing step says the helper vanishes at p, which means p **does** divide b × c. Contradiction.

With 1 + 8 = 9, b × c = 72. The prime 3 divides 72, so the lemma cannot return it. For p = 5, 72⁵ leaves
remainder 2 when divided by 5: no vanishing. The contradiction only arrives once the triple is large
enough.

What the code proves is c < rad(abc)^(1 + 1/(j − 1)) once log c is large enough. So ε = 1/(j − 1), and it
comes from the loss 1/k. The constant K is explicit, but astronomically large: a tower of three
exponentials of 2. "Explicit" means it can be written down, not that it is small.

In short: the Fermat twist comes for free in the Witt coordinates, and the weights make it cost nothing.
Counting in shares makes the prime disappear, so every constant can be fixed before the prime is chosen.
After that, one good prime among a few candidates is enough for the contradiction. The bell curve is, in
our reading, the prime-free model those shares are compared with.

### The Riemann hypothesis

It is about the zeta function, which packs all the primes into one formula. Here s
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
- **Established mathematics:**
  - Liouville's bound for √2;
  - the Mason–Stothers theorem and its proof;
  - the Fermat derivative and Witt coordinates;
  - the amplification scheme of Thue, Siegel, Roth, Bombieri and Vojta, in which the loss grows like
    k × log k against k²;
  - the record 2 + 3¹⁰ × 109 = 23⁵.
- **Read in the code** (two independent readings, checked against the source line by line):
  - the vanishing lemma for Witt coordinates, which says "there is a good prime" with constants depending
    only on k;
  - the weights p^(j+1−n);
  - the shares that do not depend on p;
  - the abc proof by contradiction, with ε = 1/(j − 1) and a tower-shaped constant.
- **Our reading:**
  - that the vanishing step is a Thue–Siegel–Dyson-type argument;
  - that the prime-free model is the bell-curve limit of section 7;
  - that this rule is the "one thing" behind all the released proofs.

  We read the code, but we have not compiled it, because it needs hours on a large machine.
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
