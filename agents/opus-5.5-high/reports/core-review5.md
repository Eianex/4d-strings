# core-review5: revisión independiente de R8397 (criterio del sexto de vuelta)

## 1. Derivación propia, escrita antes de leer la prueba de Astra

Solo se ha usado el enunciado del encargo. Aquí G es un subgrupo finito de SU(3), |G| es par, y existe una
red Λ de rango seis en C³ = R⁶ con GΛ = Λ. K = O(G) es el mayor subgrupo normal de orden impar.
Escribo ω = e^{2πi/3} y t = diag(ζ, ζ, ζ⁻²) con ζ = e^{2πi/6}, es decir (1,1,-2)/6.

**Paso A. t está en G (salvo conjugación) si y solo si ω·1 está en G.** t⁻² = ω⁻¹·1, luego t da el escalar.
Al revés, |G| par da una involución s; con determinante 1 es diag(-1,-1,1) en alguna base, y
sω = diag(-ω,-ω,ω) = t⁻¹, sω² = t. Para cada s hay dos elementos, inversos uno del otro: uno es (1,1,-2)/6
y el otro (-1,-1,2)/6. Este paso no usa la red.

**Paso B. Si ω·1 ∈ G, K no fija ningún vector.** ⟨ω·1⟩ es normal e impar, luego está en K. No usa la red.

**Paso C. Órdenes impares permitidos.** La red hace entero el polinomio característico de g sobre R⁶, así que las
raíces primitivas de cada orden aparecen todas con la misma multiplicidad.
- Orden 5: ocupa 4 dimensiones, los valores en C³ son (a, b, 1) con b distinto de a y de a⁻¹; ab = 1 es imposible.
- Orden 9: ocupa las 6; ±1±2±4 nunca es 0 módulo 9 (±7, ±1, ±3, ±5). Imposible.
- Orden 7: ocupa las 6; ±1±2±3 = 0 módulo 7 solo da (1,2,4)/7 y su inverso. Es posible.
- Orden 21: haría falta 12, u 8 = 6 + 2, dimensiones. Imposible. Otros primos y potencias: φ > 6.

**Paso D. El primo 7 no divide a |K| si |G| es par.** El subgrupo de Sylow de 7 en G es abeliano (sus irreps tienen
dimensión potencia de 7) y de orden 7 como mucho: en 7×7 diagonal habría elementos con un valor propio 1.
Sea P = Z7 en K. K es resoluble (Feit-Thompson; aquí basta Burnside, porque |K| = 3^a 7). O_3(K) = Q tiene
exponente 3, luego |Q| ≤ 27: su parte diagonal tiene como mucho 9 elementos e índice como mucho 3. P actúa sobre Q
sin puntos fijos porque no hay orden 21, luego |Q| = 1 módulo 7. Los valores 3, 9, 27 dan 3, 2, 6: Q es trivial. El
subgrupo de Fitting de K es entonces P, característico, y por tanto P es normal en G. Una involución s de G
centraliza P o lo invierte (es la única involución de Aut Z7 = Z6). Si centraliza, s·p tiene orden 14 con
valores propios de orden 7 y de orden 14 a la vez, y necesitaría 12 dimensiones. Si invierte, (1,2,4)/7 sería conjugado de
(6,5,3)/7, con espectro distinto. Contradicción.
Lectura: Z7 y 7:3 solo son núcleo impar cuando G entero es impar; no hay G de orden 14 ni 42.
PSL(2,7) tiene núcleo trivial. PSL(2,7) × Z3 tiene orden 21 y no conserva una red.

**Paso E. K es un 3-grupo sin vector fijo: entonces contiene ω·1.** Si K no es abeliano, es irreducible (dimensiones 1 o
3) y su centro, no trivial, es escalar: contiene ω·1. Si K es abeliano, es diagonal con exponente 3 y está en el
grupo de orden 9 generado por ω·1 y (0,1,2)/3. El total contiene ω·1; de los cuatro subgrupos de orden 3, uno
es ⟨ω·1⟩ y los otros tres fijan un eje. K = 1 fija todo.

**Conclusión: el criterio es cierto** para G en SU(3), |G| par y red de rango seis. Las tres hipótesis hacen falta:
- sin red: Z10 = ⟨(1,1,3)/5, (1,1,0)/2⟩. K = Z5 no fija nada y no hay ω·1. Es mínimo: un K de orden 3 sin
  vector fijo y con determinante 1 es escalar, así que |K| ≥ 5 y |G| ≥ 10. Otros: Z14 y Z18 = ⟨(1,2,6)/9⟩ × Z2;
- sin paridad: Z7 = ⟨(1,2,4)/7⟩, con red;
- en U(3): Z6 = ⟨(1,1,2)/3, -1⟩, con red A2³, sin ω·1.

**Paso F. Corolario físico (como lo entiendo a partir del enunciado).** Sin torcer, los fermiones de una quiralidad
en la representación R son Hom_G(3, W_R) y los de la otra Hom_G(3̄, W_R), con W las corrientes izquierdas. Si
|G| = 2·impar, K tiene índice 2 y es el único subgrupo de índice 2. Si las dos copias se intercambian según G/K,
W = Ind_K^G U y, por Frobenius, el balance es dim Hom_K(3,U) - dim Hom_K(3̄,U). Si K fija un vector, los pasos C-E dejan
K = 1 o ⟨(0,1,2)/3⟩, y 3 y 3̄ coinciden al restringir a K: todo balance es 0. Luego **un balance distinto de cero en las
corrientes intercambiadas obliga a tener el giro.** Cuentan solo esas corrientes: las que no se intercambian no son inducidas.
Si el estabilizador H de una copia es par, puede ser complejo sin tercio: H = Z4 = ⟨(1,1,-2)/4⟩. El
orden mínimo de G es entonces 8. El recíproco (giro implica balance distinto de cero) no se sigue.

**Límite físico previsto.** En una cuerda asimétrica lo que se conserva siempre es la red de Narain, no una red de rango
seis solo derecha. Con imagen derecha cuasicristalina la hipótesis falla y hay que comprobarla.
