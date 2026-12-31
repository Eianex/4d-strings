# core-flatsix: ¿obliga el espacio plano a un lazo al 1/6? (derivación propia, en curso)

## 1. Derivación propia

*He leído antes core-flat y core-price: no es una lectura a ciegas. Esta sección está escrita y guardada antes que las demás.*

**Notación.** Z = la suma de un lazo sobre *todos* los estados a lo ancho, bosones menos fermiones, sin el movimiento de avance. a(E_L, E_R) = bosones menos fermiones con energía izquierda E_L y derecha E_R. Las partículas tienen E_L = E_R. Los demás estados no son partículas, pero están en la suma. N = número de supercargas. n = campos interiores solo derechos de peso 1/2.

**Hipótesis de esta sección, dichas en llano:**

- **C1.** Lados 24 y 12, D = 4, espacio plano e interior con energías separadas.
- **C2.** Normas positivas y un solo vacío.
- **C3.** La lista es completa: cada estado de la suma es un campo de la superficie, y todos son locales entre sí.
- **C4.** Las compañeras de superficie van por la regla usual: vibraciones NS = bosones, R = fermiones, en todos los sectores.

### 1.1 Cada término cero ⇒ supercarga (R15660)

1. Si Z = 0 para todo τ, cada a(E_L, E_R) es cero. *Integrar en τ₁ fija E_L − E_R; lo que queda es una suma de exponenciales distintas en τ₂, que son independientes.*
2. Miro **una sola casilla:** E_L = −1, E_R = 0. Son los estados con el lado de 24 en su vacío.
3. *Bosones.* Con C2, peso izquierdo cero quiere decir campo solo derecho. De peso 1/2 hay 2 de la dirección a lo ancho y n del interior. Suman **2 + n**. Los 2 están siempre: son el gravitón sin su vibración izquierda.
4. *Fermiones.* 1/8 del espín exterior y 3/8 del interior. Con las dos manos, cada campo interior da **2**.
5. Cada uno de esos fermiones es una corriente solo derecha de peso 1. Por C3 está en la lista y es local con todos los campos. Su integral se conserva: es una supercarga. Así que son 2N.
6. 2 + n − 2N = 0. **N = 1 + n/2 ≥ 1.** ∎

*Vale en sectores girados o no, y para interiores que no son giros.* No usa el orden del giro. No hay más signos: con C4 ningún bosón de esa casilla puede restar.

**Al revés también.** Una supercarga junta cada bosón con un fermión de iguales E_L y E_R, luego Z = 0. Por tanto:

    cada término cero   ⇔   la casilla (−1, 0) es cero   ⇔   hay una supercarga

### 1.2 Materia con mano ⇒ una sola supercarga (R15661)

1. Si n ≥ 1, hay un campo interior solo derecho de peso 1/2. En los fermiones tiene un modo que no cuesta energía y cambia la mano, sin tocar las cargas de la izquierda.
2. Cada fermión sin masa tendría entonces su copia de la otra mano. *Es el argumento de la sección 2 de Banks, Dixon, Friedan y Martinec, abierto.*
3. Los quarks tienen mano. Luego n = 0 y **N = 1 exacto**. ∎

### 1.3 Supercarga ⇒ carga común de nivel 3 (R15662)

La supercarga es (espín exterior) × (fantasma) × Σ, con Σ interior de peso 3/8.

1. En ⟨Q Q̄ Q Q̄⟩ los exponentes son enteros por C3. Los de fuera dan −1/4 − 3/4 = −1 entre manos opuestas, y −1/2 − 1/4 + 3/4 = 0 entre manos iguales.
2. Luego, con la escala fija, ⟨ΣΣ†ΣΣ†⟩ = [x(1 − x)]^(−3/4) R(x), con R sin cortes.
3. R no tiene polos en 0 ni en 1: allí manda el vacío, que es único. Entre dos Σ iguales el peso no baja de 0, y como los exponentes son enteros no baja de 1/2. Así R crece como mucho como x: R = 1 + r x.
4. Los dos límites con el vacío dan R(0) = 1 y R(1) = ±1. Luego r = 0 o r = −2.
5. El coeficiente de x es el cuadrado del acoplo de Σ a corrientes de peso 1: 3/4 + r. Con r = −2 sale −5/4, una norma negativa. **Queda r = 0 y 3/4.**
6. Existe pues una corriente J. El peso que lleva esa carga es (3/4)/2 = **3/8, todo el de Σ**. Si Σ lleva carga 3/2, el nivel de J es (9/4)/(3/4) = **3**. ∎

*Es la prueba de Banks y otros (su sección 3), abierta y rehecha. Cambio un paso:* ellos quitan el caso 1/2 del punto 3 con el álgebra de supersimetría; aquí lo quita la norma positiva.

### 1.4 Carga entera, y el precio (R15663)

1. Q es local con todo bosón. Los exponentes son −1/2 + q/2 si el bosón no tiene espín, y −1/2 − 1/2 + q/2 si es una fuerza.
2. Así que **q es entera en todos los bosones**: impar en los de espín 0, par en las fuerzas.
3. Una carga q pesa al menos q²/6. Una partícula sin masa tiene 1/2 en total en ese lado.
4. *Fuerzas:* el 1/2 lo gasta el índice de espacio. Queda q = 0. **Pagan 0.**
5. *Espín 0 sin masa, el Higgs entre ellos:* q²/6 ≤ 1/2 con q impar da q = ±1. **Pagan 1/6.** Queda 1/2 − 1/6 = 1/3 para lo demás.
6. *Fermiones sin masa:* q es semientera y q²/6 ≤ 3/8. Quedan ±1/2 y ±3/2. Con ±3/2 la carga gasta todo, y el lado derecho es Σ solo: son las compañeras de las fuerzas, sin mano neta.
7. Un quark con mano tiene pues q = ±1/2 y paga 1/8 + 1/24 = **1/6**. Su compañero, q = ±1, también 1/6. ∎

**No hace falta el signo de core-price (su hipótesis H2).** Allí la supercarga podía faltar en la lista y volver con un signo. Aquí está en la lista.
