- **Eslabón de la ley:** el paso 3. ¿Por qué 2 × 3 y no una operación de orden ocho, que también llena el sitio? **Decisión en 4D que cambia:** el ocho sale de la cadena sin suponer nada del lado de las cargas.
- **Impuesto:** las cinco frases de `core-chain` (Espín, Una, Todo gira, Paso propio, Cero), con la operación actuando a la derecha con todo su orden.
- **Deducido:** el orden 8 es imposible. En D = 4 quedan la media vuelta (orden 4) y el tercio (orden 2 × 3), ambos con los tres planos iguales.
- **Seguir o cerrar:** R8399 **se sostiene con hipótesis**, y dentro de la cadena esas hipótesis ya estaban puestas. Punto cerrado.

# core-review9: el ocho y el número entero (revisión de R8399, de Astra)

> **Nota del 31 de diciembre de 2026, integración 93.** Segunda comprobación de R8399 con otros métodos en R15100 a R15105.

> **Nota del 30 de diciembre de 2026, integración 89.** Registrado como R14340 a R14343. Programa repetido, misma salida. R8399 es de Astra; aún no está en nuestro registro.

## Para el propietario

**La cuenta, por pasos.** Cuando la cuerda se cierra después de aplicar la operación, hay un número de estados de energía mínima. Ese número tiene que ser entero, porque cuenta estados. Es un producto de dos partes:

1. **Lado de las cargas.** Al llenarse el sitio, esta parte queda fijada por completo. Para el orden 8 vale 16.
2. **Lado del espín.** Cada plano girado una fracción t de vuelta aporta 2 × sen(180° × t). Un cuarto de vuelta aporta √2. Media vuelta aporta 2.
3. **Producto.** Tres cuartos de vuelta: 16 × √2 × √2 × √2 = 32√2 ≈ 45,25. Un cuarto y dos medias: 16 × √2 × 2 × 2 = 64√2 ≈ 90,51.

No existen 45,25 estados. **El orden ocho cae.**

Con el orden 2 × 3 la misma cuenta da un entero: 12√3 × √3 × √3 × √3 = 108.

**Qué no dice.** No explica el 4 ni por qué nada debe empezar bajo cero. Tampoco elige el tercio frente a la media vuelta: esa pareja sigue empatada.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Revisión de otro modelo. Mi [derivación](core-review9-derivation.md) se guardó en el commit 856146b7 **antes** de abrir la nota de Astra; solo conocía el enunciado. Programa exacto: [core_review9.py](../scripts/core_review9.py). Salida: [core_review9.txt](../data/core_review9.txt). La afirmación es el issue #1189; el PR es el #1190.

## 1. Comparación
Las dos pruebas coinciden paso a paso: F = η(4τ)² / η(8τ)⁴, coeficiente 16, factores 2 sen(πt), giros (1,1,1)/4 y (1,2,2)/4, 32√2 y 64√2. No he encontrado ningún error. *Estado: simbólico.*

Añado un detalle. Astra separa la parte bosónica. Con los fermiones puestos sale igual: el estado derecho más bajo es único en los dos giros, un espinor con mitad del peso² igual a 7/32 y 5/32. No hay cancelación entre bosones y fermiones que esconda la fracción.

## 2. La hipótesis crítica
«La traza en la clase de g es un recuento ordinario de estados.» **En la clase de `core-chain` no es una suposición nueva.** Razón:

1. El espacio interno derecho son seis bosones libres. Conservar la supercorriente, ψ·∂X, obliga a que la operación sea un giro lineal, quizá con un desplazamiento. Si todo gira, el desplazamiento se quita cambiando el origen.
2. Los bosones, izquierdos y derechos, forman por sí solos una teoría completa. Los fermiones derechos van aparte porque la cuerda de partida tiene un solo bloque derecho (vector menos espinor).
3. En esa teoría, la clase de g es un espacio de estados. Su traza sin insertar nada es una suma de unos. Eso no necesita ajuste de niveles ni proyección.
4. El bloque escalar tampoco se añade: el factor derecho se conoce y no es cero, así que F hereda la ley de transformación.

## 3. Salidas examinadas

| Salida | ¿Escapa? |
|---|---|
| El orden se dobla (espinores o red) | No. El 8 ya es el orden completo, espinores incluidos. Si la red lo dobla, el orden es 16: 24 maneras, y caben 24 ÷ 24 = 1 direcciones, no 2 |
| Signos o fases en los estados mínimos | No. Una fase no cambia el módulo, 32√2 |
| Momento fijo a la derecha | Lo prohíbe «Todo gira». Sin esa frase, sí escapa |
| Parte fija de la red izquierda | No. Su volumen ya está dentro del 16. Astra lo dice y es correcto; ponerlo otra vez sería contarlo dos veces |
| Otros giros | La lista {111, 122} es completa si g⁴ es el signo: cuartos de vuelta con suma impar |
| Operación que a la derecha tiene orden menor, como (2,2,2)/4 con orden 8 a la izquierda | Pasa el recuento (16 × 8 = 128). Pero g⁴ actúa solo a la izquierda. Se divide primero por ella y queda la media vuelta de orden 4: nada nuevo |
| Varios bloques, partida ya sin supersimetría, dos operaciones | **Sí escapa.** Quedan fuera por Espín y Una, no por esta prueba |
| Lado derecho que no sea de bosones libres | **Sí escapa.** Los factores podrían llevar otro √2. Sin ejemplo |

## 4. La cuerda guardada de orden ocho (R11327 a R11329)
Es **compatible** con R8399. Su giro es (9,3,2)/8.

- **Hipótesis que rompe: solo Paso propio.** Su cuarta potencia todavía da media vuelta a dos planos; no es el signo solo.
- **Predicción:** 16 × 2 = 32, entero.
- **Comprobación directa**, contando vectores de E8 × E8 y osciladores sin usar S: el lado izquierdo tiene 8 estados en energía 0 y 32 en 1/8. Con el 2 del toro izquierdo son 16 y 64. F da 16 × (1 + 4 q^(1/8)). **Coincide en los dos niveles.** Con el 2 derecho salen 32.

**Más fuerte de lo que Astra enuncia.** De los ocho giros que actúan a la derecha con orden exactamente 8, solo (1,2,3)/8 da un entero, sea cual sea el lado izquierdo. Eso explica por qué la lista de `core-tension` encontró esa cuerda y ninguna con (1,3,4)/8.

## 5. Órdenes 9, 11 y 6
- **9:** F = η(3τ) / η(9τ)³, coeficiente 9√3. De 19 giros solo (1,2,4)/9 da entero: 9√3 × √3 = 27. Es la cuerda guardada de orden 9. No contiene el signo.
- **11:** imposible con cualquier giro. La traza sobre el primer nivel sería −1/5, y una suma de raíces de la unidad no puede ser una fracción. Ya estaba en R2463.
- **6:** los cuatro giros de orden 6 dan entero: 36, 72, 108 y 144. El recuento no elige entre ellos.

## 6. Qué cambia
- **`core-review8`, 1.3 (R14260):** la hipótesis que faltaba, «toro girado igual en los dos lados», **se retira**. R14261 queda como control: sus 252 y 254 parejas sin solución son lo que predice R8399.
- **R11480:** debe apoyarse en R8399 en lugar de R11328 para el orden 8. La conclusión no cambia de texto y gana alcance: vale para un lado izquierdo general.
- **Los tres planos iguales** pasan a ser consecuencia de las cinco frases, porque (1,2,2)/4 cae sin condición sobre la izquierda.
- **No cambia:** D = 4 ya salía con el ocho. El empate entre 4 y 2 × 3 sigue. Cero sigue sin causa.

## 7. Límites
- Todo descansa en la igualdad de R2462 y R2463, es decir, en Cero. He rehecho los órdenes en las cúspides de Γ₀(N) para 6, 8 y 9, no la demostración general de la cota.
- Nivel de un lazo, cuerda débilmente acoplada.
- El argumento de la supercorriente supone la habitual de bosones libres.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14340 | REVIEW of R8399 by a derivation written first: it holds; within R11480 its ungraded-trace hypothesis is automatic (free right bosons, linear turn, one right block) | symbolic; other model |
| R14341 | At saturation with order 8 acting faithfully on the right, only the turn (1,2,3)/8 gives a whole number of twisted ground states (32), for any left side; with order 9 only (1,2,4)/9 (27) | symbolic, exact arithmetic |
| R14342 | The stored order-8 string has 8 and 32 left states at levels 0 and 1/8 of the class of g, 16 and 64 with the left torus, as eta(4t)^2/eta(8t)^4 predicts; it only breaks Own step | numerical, exact count |
| R14343 | In the class of R11480 order 8 is excluded for a general left side, so the surviving D = 4 turns (half, third) have three equal planes without a symmetric torus action | symbolic; depends on R8399 |

R14344 a R14359 quedan libres. **Correcciones:** R11480 (depende de R8399), R14260 (quitar la hipótesis del toro). **Mapa:** ningún modelo cambia.

## 9. Comprobaciones y siguiente paso
- Corrido: `core_review9.py`, `ruff` sobre ese archivo y las cuatro pruebas de `test_astra_eight_integrality.py` en una copia temporal (4 pasan).
- **Siguiente paso:** no hace falta repasar más el ocho. Lo que queda en este eslabón es la media vuelta frente al tercio, los dos únicos que sobreviven.
