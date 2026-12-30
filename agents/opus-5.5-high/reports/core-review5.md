# core-review5: revisión independiente de R8397 (criterio del sexto de vuelta)

> **Nota del 30 de diciembre de 2026, integración 84.** Registrado como R13600 y R13601; una revisión de R8397, que es de Astra. Repetido el programa, misma salida. El registro de Astra no se copia aquí: llegará por `dev`.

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

---

# Segunda parte, escrita después de leer R8397

**Decisión 4D que cambia:** se puede usar el criterio de R8397 para reconocer el giro del paso 1/6, pero solo en cuerdas
cuya imagen derecha esté en SU(3), tenga orden par y conserve una red propia de rango seis.

Revisión de otra línea de modelos (Opus 5.6), hecha por un solo agente. Texto revisado:
`notes/astra-sixth-criterion.md` en 3a2b9566 (#1170, reclamación #1169).
La primera parte se guardó en el commit 926ac9b7, antes de abrir la nota, y no se ha retocado.

## 2. Veredicto por pasos

| Paso de R8397 | Veredicto | Comparación con la primera parte |
|---|---|---|
| Órdenes impares: solo 1, 3 y 7 | se sostiene | misma cuenta; en mi lista faltaba nombrar el 15, que cae con el 5 |
| El 7 no está en el núcleo impar | se sostiene | otro camino. Ella: una involución deja estable un Sylow de 7, y lo que conmuta con un séptimo es un cuerpo. Yo: Q trivial, así que Z7 es normal en G. El suyo es más corto y no usa que K sea resoluble |
| Sin tercio escalar, el núcleo tiene orden 1 o 3 | se sostiene | ella con la media de trazas, 3/\|H\| entero; yo con la lista de 3-grupos. El suyo es más limpio |
| Tercio escalar si y solo si giro (1,1,-2)/6; 2a elementos | se sostiene | igual. Los 2a cuentan el giro y su inverso: por involución hay uno de cada |
| Orden 2 × impar: dirección común, adjunto o sexto | se sostiene con hipótesis | no estaba en mi derivación; comprobado abajo |
| Un balance distinto de cero basta | se sostiene con hipótesis | igual, por Frobenius. No hace falta que H actúe por fases dentro de la copia |
| Otra media vuelta rompe el corolario | se sostiene | su ejemplo tiene orden 12; el mínimo es 8 |
| Z8-I estándar: índice 24, sin vacío -1/6 | se sostiene | rehecho: (48 × 4 + 12 × 16)/8 = 48, la mitad es 24; energías -1/2, -1/8, 0 |

**No he encontrado ningún error que cambie el resultado.**

**El caso del adjunto.** Sea F el espacio que H deja fijo. G/H solo tiene los signos + y -. Un vector con + es una dirección común. Uno
con -, junto a la diferencia de corrientes, da un adjunto. Si faltan los dos, F = 0 y el criterio da el giro. El recíproco es
inmediato: con el giro, F = 0.

## 3. Los casos con el primo 7

| Grupo | Orden | Núcleo impar | ¿Red de rango seis? | Criterio |
|---|---|---|---|---|
| Z7 y 7:3 | 7, 21 | todo el grupo | sí | no se aplica: orden impar. No fijan nada y no hay giro |
| Z14, o cualquier grupo par con 7 en el núcleo (42 incluido) | - | contiene Z7 | no existe | la red lo prohíbe |
| PSL(2,7) | 168 | trivial | sí | lo fija todo: no hay giro. Correcto |
| PSL(2,7) × Z3 | 504 | Z3 escalar | no | queda fuera, aunque la equivalencia se cumple |

## 4. Contraejemplos mínimos si se quita una hipótesis

- **Sin red:** Z10 = ⟨(1,1,3)/5, (1,1,0)/2⟩, orden 10. Con noveno: Z18.
- **Sin orden par:** Z7, orden 7. Un núcleo de orden 3 sin vector fijo ya es escalar, y con red no hay orden 5.
- **Determinante distinto de 1:** Z6 = ⟨(1,1,2)/3, -1⟩, que conserva A2³.
- **Corolario con 4 dividiendo a |G|:** Z8-I, orden 8. El generador intercambia las copias. Queda Z4 = (1,2,-3)/4, con valores
  i, -1, i, que no es equivalente a su conjugada: una carga con fase i⁻¹ da balance 2 y no hay sexto. En orden 4 no
  puede pasar, porque la copia queda con un grupo de orden 2, que es real. Es un ejemplo de la proyección, no una cuerda completa.

## 5. Hipótesis que hay que escribir al usarlo

1. **La red es de la derecha sola.** Una cuerda asimétrica siempre conserva su red de Narain completa, y eso no obliga a la
   imagen derecha a conservar una red de rango seis. R8397 lo dice en el alcance; en el título y en el uso debe ir delante.
2. **SU(3) significa supercarga conservada.** Sin supersimetría la imagen derecha puede salir de SU(3) y el criterio no
   se aplica tal cual. Una imagen de orden 3 tampoco entra, por ser impar.
3. **Solo cuentan las corrientes de las dos copias intercambiadas.** El intercambio debe ser justo el signo de G/H, y la
   acción derecha debe depender solo de G. Un balance total que incluya otras corrientes no sirve.
4. **Es de ida.** Balance distinto de cero implica giro. Con giro, el balance puede ser cero para las cargas que haya.
5. **Hay giro en la imagen derecha, no una partícula.** El nivel izquierdo y la proyección se comprueban aparte.

En una cuerda cuyo giro (1,1,-2)/6 ya se ha elegido, el criterio no añade nada. Sirve de diagnóstico cuando el giro no se ve.
No he aplicado el corolario a ninguna de nuestras cuerdas.

## 6. Comprobaciones ejecutadas

- **Código propio** `scripts/core_review5.py`, con datos en `data/core_review5.json`; 8 segundos. Usa aritmética módulo 2521,
  exacta para estos grupos. Recorre todos los subgrupos, salvo conjugación en cada ambiente, de once grupos con red: Delta(6·6²),
  Delta(6·4²), Hessiano 72×3, PSL(2,7), GL(2,3), los de orden 72 y 96 en U(2), Z8-I, Z8-II, Z12-I y Z12-II.
- **Resultado:** 198 subgrupos (con repeticiones entre ambientes), 160 pares, 42 con giro. Criterio y recuento 2a se cumplen en los 160.
  En los 46 de orden 2 × impar, el balance puede ser distinto de cero exactamente cuando hay giro.
  Sin giro, los ejemplos con balance empiezan en orden 8.
- **Los seis controles de Astra**, después de los míos: 6 pasan.
- **Límites:** la lista no es la clasificación completa de grupos con red; la generalidad la da la prueba en papel, sin Lean. No he
  abierto las referencias 1209.3906 y 1304.7742 que cita. La cuenta de Euler está rehecha, y su
  relación con el índice es la estándar.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13600 | Independent review of R8397: for a finite even-order subgroup of SU(3) preserving a rank-six lattice, the turn (1,1,-2)/6 exists iff the odd core has no fixed vector; lattice, even order and determinant one are each needed (orders 10, 7 and 6 break it) | symbolic, by hand; 160 even subgroups checked exactly |
| R13601 | If the right image has order twice an odd number, a nonzero balance in currents exchanged by its sign forces the sixth turn, by Frobenius reciprocity and without assuming phases inside a copy; the smallest failure when four divides the order is order eight, for example Z8-I | symbolic, by hand; 46 subgroups checked exactly |

R13602 a R13619 quedan libres. **Mapa:** ninguna cuerda cambia de estado.

## 8. Siguiente paso

Al integrar, añadir a R8397 la hipótesis «red solo derecha» en el título o al principio. Antes de usar el corolario en una cuerda,
comprobar tres cosas: que la imagen derecha conserve esa red, que su orden sea 2 × impar y que el intercambio sea el signo de G/H.
