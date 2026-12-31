- **Eslabón de la ley:** paso 3, 24 × 1/6 = 4. ¿Qué propiedad física *es* el tercer paso? **Decisión en 4D que cambia:** el precio 1/6 pasa a llamarse «la cuerda es supersimétrica, o le falta serlo por un solo signo». Es elegir una clase de cuerdas.
- **Impuesto:** cuerda cerrada débil, D = 4, lado con espín del paso 2, un solo vacío. Solo cuatro cuerdas de prueba: B, R9591, M50 y la quíntica.
- **Deducido:** carga común con valores enteros ⇔ el operador de medio espín de ese lado vuelve igual, o con el signo cambiado, al dar una vuelta alrededor de cualquier partícula.
- **Seguir o cerrar: se cierra.** La propiedad existe, pero ningún hecho observado la exige y la materia no la necesita (cuerda B).

# core-price: qué propiedad es el tercer paso

> **Nota del 31 de diciembre de 2026, integración 97.** Una frase física da el 1/6 sin la hipótesis del signo: que cada nivel se compense a un lazo ([core-flatsix](core-flatsix.md), R15663). *Es la supersimetría dicha de otra manera; el 1/6 sigue siendo optativo.*

> **Nota del 31 de diciembre de 2026, integración 92.** Segunda lectura de 3.2.1 y 3.3.4 a 3.3.6: aguantan con H1 y H2 (R14970).

> **Nota del 31 de diciembre de 2026, integración 91.** Registrado como R14740 a R14754. Los dos programas repetidos, misma salida. R14748 entra corregido: el paso 3a es «materia de una mano», y los tres planos son un caso (R14786). R14741 sustituye a R14684.

## Una página para el propietario

**La pregunta.** Un quark paga 1/6 si la cuerda tiene por dentro una *carga común* que vale un número entero en las fuerzas y en el Higgs. ¿Qué significa eso físicamente?

**Paso 1. La cuerda que lo pone en duda existe.** La cuerda B tiene materia de una sola mano y no tiene esa carga. La he rehecho con otro programa: es consistente a un lazo, da 12 familias y no tiene taquión si es grande. *Así que la materia, sola, no obliga a pagar 1/6.*

**Paso 2. La propiedad.** El lado con espín tiene un operador de medio espín: convierte un bosón en un fermión. Demos una vuelta con él alrededor de una partícula y miremos cómo vuelve.

| Cómo vuelve | Cuerda | ¿Carga común? | ¿Entera? | Precio de la materia |
|---|---|---|---|---|
| igual | quíntica | sí | **sí** | **1/6** |
| con el signo cambiado | M50 | sí | **sí** | **1/6** |
| con un cuarto de vuelta de fase | R9591 | sí | no | mezcla: 1/2, 1/6 y 1/8 |
| convertido en otro distinto | B | **no** | – | no hay un precio común |

*Regla: si vuelve igual o con el signo cambiado, la carga es entera y la materia paga 1/6. Y al revés.*

**Paso 3. Qué quiere decir.** «Vuelve igual» es supersimetría: cada partícula tiene su compañera. «Vuelve con un signo» es una cuerda a la que solo le falta eso. Se quita la mitad de estados que da el signo malo, se añaden las compañeras de la otra mitad, y sale una cuerda supersimétrica. *La carga común no se pone: aparece sola al juntar dos de esos operadores, con el tamaño justo.*

    precio 1/6 = supersimetría, quitando como mucho un signo

**¿Se puede medir?** No de forma decisiva.

- Sin el signo habría compañeras de la misma masa. No se ven.
- Con el signo, las compañeras no están en ningún nivel, y no queda ninguna igualdad de masas que comprobar.
- La energía del vacío no sale cero ni pequeña: en M50 vale +0,116 en unidades de cuerda.
- Ver compañeras ligeras tampoco lo probaría: en trozos pequeños, B también parece supersimétrica.

**Los tres pasos, dichos con honradez.**

1. Vibrar: 24 direcciones. Lo fuerza la consistencia, con hipótesis.
2. Media unidad de espín: 8 direcciones. Lo pide que existan electrones.
3. Tres planos que giran: 2 direcciones, D = 4. Lo piden los quarks de una mano. **El precio 1/6 es un añadido que nadie fuerza.**

**Confianza.** *Demostrado a mano, con las constantes comprobadas por código. Supone que el interior es una teoría completa y que el signo es una simetría de todas las interacciones, no solo de la lista de estados. Astra ha comprobado el paso del 1/6 y las constantes; el último detalle de los signos, aún no.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14740 a R14749, solo propuestas. **Repaso final** tras la lectura de Astra de dc18d60a: cambian el paso A, un signo y la sección 3 entera. Orden más bajo en la fuerza de la cuerda. Segundo programa: [core_price_pass.py](../scripts/core_price_pass.py), con [salida](../data/core_price_pass.txt). Programa: [core_price.py](../scripts/core_price.py), 21 segundos. Salida: [core_price.txt](../data/core_price.txt). Sin pretensión de novedad: el ingrediente (flujo espectral) es conocido.

| Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|
| cuerda heterótica débil, D = 4, vacío único | quarks de una mano; ninguna compañera vista | propiedad P ⇔ carga común entera ⇒ 1/6 | «mano ⇒ 1/6»: B. «Sin taquión ⇔ carga entera»: M50 con líneas y R9591 |

**Palabras.** *J*: la carga común, corriente derecha de peso 1 que completa la supersimetría de superficie a N = 2; con contenido 9 su nivel es 3. *q*: su valor. *s*: el espín exterior, de nivel 1. *Bosón* y *fermión*: en el espacio. *S (hipótesis)*: J existe y q es entero en todos los bosones.

## 1. Segunda lectura de la cuerda B (R14740): se mantiene

El programa antiguo no se ha leído; sí su tabla de definición y su salida guardada.

**1.1 Cierra sobre espinores.** Los levantamientos son γ₁γ₂γ₃γ₄, γ₃γ₄γ₅γ₆, γ₂γ₄ y γ₄γ₆. A mano:

- Cuadrados: g₁² es la vuelta e₁ + e₅ y (γ₂γ₄)² = −1. g₂² = e₃ + e₅ y (γ₄γ₆)² = −1. Los de θ₁ y θ₂ son 1, sin vuelta.
- g₁ y g₂ anticonmutan como espinores; como movimientos difieren en e₄.
- g₁ y θ₂ anticonmutan, y difieren en e₅. g₂ y θ₁ anticonmutan, y difieren en e₃ + e₄.
- Las demás parejas conmutan, con vueltas de signo +.

Todo cuadra con «signo − al dar la vuelta en 4 y en 5», y solo con eso hace falta. *Código:* 256 productos, 0 choques.

**1.2 Es invariante modular a un lazo.** La función es la suma sobre parejas de movimientos (a, b) que conmutan:

    Z = (1/1024) Σ caja(a,b) × E₈(v,w) × E₈(0,0) × conj[ Der(v,w) ]

1. Dos elementos de Spin(6) que conmutan están en un mismo toro. Así cada pareja se escribe con dos desplazamientos v y w.
2. Izquierda y derecha llevan *los mismos* v, w. Bajo τ → τ+1 cada lado gana la fase exp(±iπ v·v), y la condición es V·V − v·v = 0 y V·W − v·w = 0. Se cumple por ser V = v.
3. Cambiar v en un vector del retículo tampoco deja fase, por lo mismo.
4. Las seis cajas son integrales sobre caminos en un toro real: no llevan fase. ∎

*Código, dos puntos τ y seis radios distintos:* error 2·10⁻¹⁵ a 6·10⁻¹⁵ bajo τ → −1/τ y τ → τ+1. Ninguna pareja cierra como movimiento y falla como espinor.

**1.3 Doce familias netas.** Índice calculado con las mismas parejas y una etiqueta de SO(10): **12**. A mano: las 12 operaciones fuera de Z₂ × Z₂ tienen medio paso en una dirección quieta, luego actúan sin puntos fijos; 96 ÷ 4 = 24 y 24 ÷ 2 = 12. Los signos de espinor de los puntos fijos se relacionan por giros que conservan la orientación, y todos suman con el mismo signo.

**1.4 Sin carga común.** No queda ninguna 1-forma ni 2-forma. Los cuatro espinores de una mano son irreducibles (norma 1). Un campo solo derecho exige peso izquierdo 0; los sectores girados o con vuelta impar empiezan a la izquierda en 1/4 o 1/2. Con radios genéricos no hay otros. ∎

**1.5 Taquiones: la cota mejora.**

| Direcciones giradas | comienzo izquierdo, derecho | menor (vueltas)² | radio² que basta |
|---|---|---|---|
| 0, vuelta impar | −1/2, −1/2 | 1 | 2 α′ |
| 2 | −3/4, −1/4 | 1/4 | 8 α′ |
| 4 | −1/2, 0 | – | – |

Basta radio² ≥ **8** α′ en cada dirección (R14682 decía 16, que también vale). *Con radio₄² < 2 α′ sí hay taquión:* un 10 de SO(10) que da una vuelta en la dirección 4, combinación simétrica de las dos orientaciones. Así que B **no** es estable a todo tamaño.

## 2. El hueco que vio Astra, reparado (R14741)

La sección 5.3 de core-noplanes usaba exp(3iH) «porque es local con todo». Con q semientero ese campo cambia de signo alrededor de un fermión, y no toca el espín exterior. *La objeción es correcta: como estaba, no era una prueba.* Sigo su propuesta.

**Paso A. En los fermiones q es semientero (prueba de Astra, comprobada a mano).** No usa productos de fermiones ni vacío único.

Sea Z = bosones − fermiones, la traza completa con ángulos para q y s. U suma una vuelta a un ángulo y V es su conjugada por S.

1. En los fermiones s es semientero, así que (1 + U_s) Z = 2 × bosones. «q entero en los bosones» es *lo mismo* que U_q (1 + U_s) Z = (1 + U_s) Z.
2. Conjugando con S: V_q (1 + V_s) Z = (1 + V_s) Z.
3. Miremos solo s semientero. V_s cambia s en 1 y el peso en s + 1/2, que es entero. Los términos de Z y de V_s Z son todos de fermión, con el *mismo signo*: ninguno se cancela, y todos cumplen h_L − h_R entero respecto al comienzo.
4. V_q lleva ese conjunto en sí mismo. Cambia el peso derecho en q + 3/2 y no toca s ni la izquierda. Luego q + 3/2 es entero en cada término. ∎

*Lo que pide:* una traza completa que separe todas las multiplicidades, no un índice; y que S actúe sobre ella solo con el factor exp[iπ(3z_q² + z_s²)/τ], sin fase relativa entre las condiciones de contorno. Es así porque J y s son corrientes de la cuerda: sus ángulos no cambian el peso de cada condición. *Mi prueba anterior, con productos de dos fermiones, no hace falta y se retira.*

**Paso B. El flujo.**

1. Ya q − s y q + s son enteros en *todo* el espectro. La traza refinada tiene periodos (1, −1) y (1, +1).
2. J es de nivel 3 y s de nivel 1. S y esos periodos dan (dq, ds) = (3, ∓1), con dh = q ∓ s + 2.
3. La igualdad vale para todo τ y para todos los ángulos de las fuerzas izquierdas. Luego iguala multiplicidades, peso izquierdo y cargas izquierdas incluidos. Bosones y fermiones no se cancelan entre sí, porque s los distingue. La proyección ya está dentro de la traza.
4. (−3/2, +1/2) → (3/2, −1/2) con dh = −3/2 − 1/2 + 2 = 0. Y (−3/2, −1/2) → (3/2, +1/2) con dh = 0.
5. Sumando: los estados con |q| = 3/2 tienen mano neta cero, en cada representación izquierda. Quedan los de |q| = 1/2, que pagan 1/8 + 1/24 = 1/6. ∎

No se supone que «todo campo local esté». *Hipótesis:* función de un lazo completa e invariante, y corrientes J y s conservadas de niveles 3 y 1. *Comprobado en M50:* periodos con error 10⁻¹⁵, los dos flujos con 3·10⁻¹¹; el periodo (1, 0) falla, como debe.

## 3. La propiedad P (R14742 a R14744, R14750 a R14754)

**P.** *La teoría de superficie tiene una simetría κ de orden 1 o 2. En su sector girado hay un campo solo derecho Q: espinor exterior por un campo interior Σ de peso 3/8.*

**Hipótesis que se usan, dichas en llano:**

- **H1.** El interior es una teoría completa con fermiones: sus dos condiciones de contorno tienen productos asociativos, de norma positiva y con un solo vacío. *Que cuadren las funciones de un lazo no basta.* La usan los dos sentidos.
- **H2, solo para P ⇒ S.** κ respeta *todos* los productos y a G. Se puede dibujar como una línea que se mueve sin coste; dos líneas juntas desaparecen, y los campos de sus extremos tienen productos asociativos y de norma positiva.

### 3.1 El truco: diez fermiones en lugar de dos

Sea 𝒞 el interior (izquierda completa, derecha con c = 9 y G). Se cambian los 2 fermiones exteriores por 10, y se suma sobre las mismas condiciones de contorno, con un E₈ derecho de relleno. Es el mapa habitual a la cuerda bosónica. Con H1, 𝓑 es sumar sobre los signos de una teoría de fermiones: local, bosónica, unitaria y sin fantasmas. En ella el espinor exterior pesa 5/8, y

    5/8 + 3/8 = 1:  Q pasa a ser una corriente j en el 16 de SO(10)

*Así los cuatro espinores se cruzan con álgebra de corrientes, sin signos de fantasmas.*

### 3.2 P ⇒ S: J aparece y su nivel es 3 (R14751)

1. *j es local consigo misma (deducido de H1 y H2).*
   - Dos líneas κ solo pueden recolocarse con un signo ω = ±1. Con ω = −1 los espines del sector girado serían 1/4 más medios. j tiene espín 1: ω = +1.
   - j × j y j × j† caen en 𝓑, y son solo derechos. 𝓑 es bosónica y local, luego sus pesos son enteros: aparecen potencias enteras de z − w, sin cortes.
   - Al intercambiar dos extremos de κ de espín entero queda un signo ε. Depende solo de las líneas, y es el mismo para j j y para j j†.
   - ⟨j j†⟩ = 1/(z − w)² es simétrica, y su coeficiente es una norma positiva en los dos órdenes. Luego **ε = +1**: intercambio bosónico.
   - Las funciones de j, j†, T y J son entonces racionales y simétricas. Deformar contornos da la identidad de Jacobi.
2. *j con j.* El conmutador es antisimétrico: 16 ∧ 16 = 120. Una corriente en el 120 pesaría al menos 21/18 > 1 a nivel 1. Luego [j, j] = 0.
3. *j con j†.* Las corrientes posibles están en 1 + 45 + 210, y el 210 pesa 24/18 > 1. Queda [j_a, j†ᵇ] = t·T + δ_aᵇ J, con J neutra bajo SO(10).
4. *Cruce de cuatro (Jacobi).* De [j, j] = 0 sale [[j_a, j†ᵇ], j_c] = [[j_c, j†ᵇ], j_a]. El producto t·t en el 120 vale (21 − 45/2)/2 = **−3/4**. Luego

       [J, j] = +3/4 j     y     ⟨J J⟩ = 3/4

   *Sin mezclas:* con b = a ≠ c, el término de J no está a la derecha, y [J, j_c] sale en las propias j. La norma de J es la invariancia de la métrica: ⟨J, J⟩ = ⟨[j_a, j†ᵃ], J⟩ = 3/4. *J no puede ser cero.*
5. Con q(j) = 3/2 la escala es 2, y el nivel es 4 × 3/4 = **3**. El peso que lleva J es (3/4)/2 = **3/8**: todo el de Σ. Por tanto Σ = exp(i√3 H/2) exactamente.
6. *Control sin SO(10):* ⟨ΣΣ†ΣΣ†⟩ = (z₁₂z₁₄z₂₃z₃₄)^(−3/4) (z₁₃z₂₄)^(3/4) R(x). R no tiene polos en 0 ni 1 y a lo sumo crece como x. La norma positiva da R(0) = R(1) = 1, luego R = 1. El primer término es (3/4) x: el mismo J.
7. J es neutra bajo SO(10) y de peso (0, 1): está en 𝒞, y en la cuerda.
8. *N = 2.* G₀² Σ = (9/24 − 9/24) Σ = 0, así que G Σ no es más singular que z^(−1/2). Una parte de G con carga q aporta z^(±q/2). Luego |q| ≤ 1. Al ser Σ de tipo Ramond, q es impar: G = G⁺ + G⁻. El producto G⁺G⁻ da J con coeficiente fijo y T. Es N = 2 con c = 9.
9. Alrededor de un bosón, Q da ±exp(iπq), y κ = ±1. Luego q es entero. ∎

*No hace falta el argumento de Banks, Dixon, Friedan y Martinec, que solo he leído en resumen. La conclusión es la suya.*

### 3.3 S ⇒ P, con interacciones (R14750)

1. En 𝓑, S es la invariancia de la sección 2 con SO(10) en lugar de s. El flujo (3, vector) del vacío da un estado de peso derecho 3/2 + 1/2 = 2 e izquierdo 0. La carga gasta los 3/2: el campo es X = exp(i√3 H) ψᵃ, y **está en 𝓑**.
2. J, SO(10) y X forman el álgebra de un retículo par L. Sus 40 raíces son las de SO(10). Al añadir el vector w = (espinor; 3/2), de norma 5/4 + 3/4 = 2, L pasa a ser el retículo **E₆**, con 72 raíces. L es exactamente la mitad de E₆.
3. κ = exp(2πi w·λ) es una rotación por corrientes de 𝓑: respeta todos los productos. Como 2w está en L, κ² = 1.
4. *El sector girado, en todos los sectores a la vez.* Cada campo O de 𝓑 tiene carga λ en L\*, el dual de L, porque es local con L. Su versión desplazada es Φ = O · exp(i w·H), de carga λ + w. No hace falta separar el resto de la teoría: solo se toca la carga.
   - Peso: h(λ + w) − h(λ) = w·λ + 1. Entero si κ = +1, semientero si κ = −1.
   - Vuelta alrededor de un campo de carga μ: exp(2πi w·μ), que es κ(μ).
   - Dos desplazados cambian su vuelta mutua en exp(2πi(w·λ + w·μ + w²)) = 1 si κ = +1, porque w² = 2. Su producto vuelve a 𝓑 por V₂w, que está en 𝓑 porque 2w está en L.
5. *Los productos, escritos.* Sea nᵢ = 1 si el campo i está desplazado y 0 si no, y 2m = Σ nᵢ. Si la suma es impar, la función se define cero. Si es par:

       ⟨Φ₁…Φₙ⟩ = ∏(i<j) (−1)^(nᵢ w·λⱼ) (zᵢ − zⱼ)^(nᵢ w·λⱼ + nⱼ w·λᵢ + 2nᵢnⱼ)
                  × ⟨O₁…Oₙ V₂ₘw(ζ)⟩ ∏ᵢ (zᵢ − ζ)^(−2m w·λᵢ)

   - *No depende de ζ:* V₂ₘw solo lleva carga, y el último factor quita justo esa dependencia.
   - *Local:* con κ = +1 todos los exponentes nuevos son enteros.
   - *Bosónica:* al cambiar i por j, la potencia da (−1)^(nᵢ w·λⱼ + nⱼ w·λᵢ), y el factor de orden da lo mismo. Se cancelan.
   - *Asociativa:* el factor de orden es bilineal. Al juntar dos desplazados la carga gana 2w, y w·2w = 4 es par: el signo no cambia. El resto son funciones de 𝓑, ya asociativas.
   - *Positiva:* desplazar la carga es una operación unitaria. *Los demás campos* salen de estos con las corrientes.

   *Así el signo cubre todas las cargas de L\*, ligadas o no al resto y a la izquierda; no se usa solo que E₆ sea par.* Es la construcción conocida del sector girado por una corriente.
6. Tomando O = 1 sale j, y las demás componentes girando con SO(10). **𝓑/κ contiene E₆ a nivel 1.** Al volver a 2 fermiones, j es Q: una supercarga local. ∎

**Tres formas de lo mismo:**

| Con carga entera (S) | Con el espín (P) | Con el retículo |
|---|---|---|
| J de nivel 3, q entero en bosones | Q vuelve igual o con signo | el lado derecho de 𝓑 contiene L, la mitad de E₆ |
| | si vuelve igual | contiene E₆ entero: supersimetría |

La última da un criterio sin κ: ser local con X equivale a q entero en los bosones.

### 3.4 El signo de un lazo (corrección de Astra)

κ = −exp(iπ(q + s)). Si κ = +1 en todo el espectro, q + s es *impar* y (1/2, 1/2) es un **antiperiodo**: Z(z + ½) = −Z(z). No es un periodo, como decía la versión anterior. Al conjugar, el medio flujo lleva Z a −Z. Ese signo es justo el cambio bosón ↔ fermión, y en z = 0 da bosones = fermiones.

Si κ no es trivial, las cuatro funciones del cociente son Z, −U Z, −V Z y su imagen por T, con U y V de medio paso. U y V conmutan: la fase es exp(2πi(3/4 + 1/4)) = 1. *Comprobado en M50:* la mitad κ = +1 da 1508232935,058 y su medio flujo −1508232935,058; suman cero con 13 cifras.

### 3.5 Qué queda demostrado y qué no (R14752)

- **Demostrado, a nivel de traza:** S ⇒ precio 1/6, el flujo y el espectro de la cuerda madre.
- **Deducido, para productos en la esfera:** S ⇒ P con H1, y P ⇒ S con H1 y H2. La madre es el cociente por κ.
- **Conjetura:** que baste con *«un campo derecho que vuelve con ± alrededor de cada estado de la lista»*. Paso que falta: que ese signo sea compatible con todos los productos, y que cuatro de esos campos tengan una función asociativa y positiva. Sin eso Q puede ser un entrelazador externo, y 3.2 no empieza.
- **No calculado:** las amplitudes de la cuerda madre con más lazos, con su medida de supermóduli. κ no tiene anomalía, y el cociente debería cerrar en toda superficie por el resultado general de cosido. *Aquí no se demuestra, y Astra no lo ha revisado.*

**Atención a la lectura floja.** «Ese lado tiene *algún* operador de medio espín, aunque el otro lado lo quite» **no sirve**. Campos así hay localmente en B, porque ψ es libre. Hace falta que vuelva a sí mismo.

| Q vuelve… | J | q entero | Ejemplo |
|---|---|---|---|
| igual | sí | sí | quíntica |
| con un signo | sí | sí | M50 |
| con otra fase | sí | no | R9591: fases 1/4 y 3/4 en las ocho opciones de Q |
| mezclado con otros | no | – | B: γ₂γ₄ y γ₄γ₆ anticonmutan |

**¿Es solo cambiar de palabras?** En parte sí: P es la cara «espín» de la misma carga. Lo que añade es la lectura (supersimetría salvo un signo), que J no se supone sino que sale, y la construcción de la cuerda madre. Que E₆ y la supersimetría van juntas es conocido (Lerche, Schellekens y Warner).

## 4. Las otras dos candidatas caen (R14745, R14746)

**(ii) Sin taquión a todo tamaño interior.** Falla en las dos direcciones.

- *S no obliga a (ii):* M50 no tiene taquión a ningún tamaño del toro, pero sí con campos sin girar encendidos (R11471). Sus hijas con líneas lo tienen con el toro pequeño, y las líneas no tocan J.
- *(ii) no obliga a S:* R9591 no tiene taquión en su punto y su giro solo derecho no deja tamaño neutro libre. *Es un contraejemplo flojo: la condición se cumple porque no hay nada que variar.*
- La quíntica (sí, sí) y B (no, no) no distinguen.

**(iii) Toda la materia de una mano paga lo mismo.**

- *S obliga a (iii):* sí, sección 2.
- *(iii) no obliga a S si el precio se lee sector a sector:* en B cada fermión escribe 1/8 + 1/24 con los planos de su sector, y no hay carga común.
- Leído con una sola carga, (iii) ya da por hecho que J existe. Entonces R9591 no lo contradice. Sus Q son 4 sin girar, de las que una paga 1/2 y tres 1/6, menos 1 girada, que paga 1/8. Son tres precios.
- *Abierto:* si «J existe y el precio es único» obliga a q entero. Los cuatro casos no lo deciden, y no he buscado más.

| | B | R9591 | M50 | quíntica |
|---|---|---|---|---|
| S: carga común entera | no | no | sí | sí |
| **P** | **no** | **no** | **sí** | **sí** |
| (ii) sin taquión a todo tamaño | no | sí, sin nada que variar | sí en el toro, no con líneas | sí |
| (iii) un solo precio | por sectores sí; común, no existe | no | sí | sí |

## 5. ¿Es observable? (R14747)

**No, con lo que podemos medir.** El paso 3 en la forma «24 × 1/6» es elegir una clase de cuerdas, no una ley de nuestro mundo.

- *κ = +1 siempre:* compañeras exactas en cada nivel. No se observan. Si el vacío rompe la supersimetría, P describe la cuerda antes de romperse y no el espectro que vemos.
- *κ con signo:* la compañera de cada estado de H₊ es justo la que falta. No queda igualdad de masas.
- *Energía del vacío:* solo contribuyen los tres términos con κ; nada los hace cero ni pequeños (M50: +0,116 M_s⁴, R11109).
- *Taquión ligero:* sección 4, no decide.
- *Masas a primer orden:* con S, fermión + fermión + Higgs suma −1/2 − 1/2 + 1 = 0, y el Higgs paga 1/6. En R9591 las Q no tienen ese término. Un top pesado encaja con S, pero no la prueba: no excluye B.
- *Heurístico:* cerca de cada punto fijo, B es igual a una cuerda supersimétrica salvo efectos que mueren con el tamaño. *Un experimento a distancias menores que el radio de B vería P cumplida, aunque la cuerda entera no la cumple.*

## 6. Los tres pasos, en una tabla (R14748)

| Paso | Qué añade | Contenido y coste | Direcciones | Quién lo fuerza |
|---|---|---|---|---|
| 1 | la vibración | 24, coste 1 | 24 → D = 26 | la consistencia, con hipótesis (core-timelike2) |
| 2 | media unidad de espín en un lado | 12, coste 1/2 | 8 → D = 10 | la dirección del tiempo exige que ese espín venga con supersimetría de superficie; que haya espín lo pide un dato: existen electrones |
| 3a | materia de una mano | 3 de espacio + 9 por dentro; coste 3/24 + 9/24 = 1/2 | 2 → D = 4 | un dato: el quark izquierdo siente la fuerza débil y el antiquark izquierdo no. Liga dos hechos, no explica el 4 |
| 3b | P: Q vuelve igual o con un signo | 1/8 + 1/24 = 1/6 | ninguna más | **nadie.** La supersimetría lo da, y no se observa |

*24 × 1/6 = 4 vale en las cuerdas con 3b.* El D = 4 viene de 3a y no usa 3b. Con 3b, el 24 del coste es la carga común (1/24 por quark), no el recuento de direcciones del paso 1: **que los números encajen no convierte 3b en causa del 4.**

## 7. Correcciones a core-noplanes

- **R14682:** confirmada. Cambiar «at least 16» por «at least 8», y añadir «con radio₄² < 2 α′ tiene taquión».
- **R14684:** el enunciado queda; *la prueba 5.3 se sustituye por la sección 2.* Añadir hipótesis: traza refinada completa y covariante.
- **R14683:** añadir que J *entera* equivale a supersimetría salvo un signo.
- **R14686:** se mantiene, con P al lado. «Sin supersimetría en el espacio» es cierto, pero toda cuerda así es media cuerda supersimétrica.
- **R14680, R14685, R14687:** sin cambios. **R14681 (cuerda A):** no revisada. El veredicto no la necesita, porque B se mantiene.

## 8. Límites

- Orden más bajo y un lazo. De B no se conocen ni la energía ni la fuerza que fija sus radios. No es candidata.
- S ⇔ P vale con H1 y H2, escritas al empezar la sección 3; su alcance, en 3.5.
- El mapa de 2 a 10 fermiones y el cociente por una rotación de corrientes son construcciones habituales, usadas y no rehechas.
- Quíntica: sin cálculo nuevo; es supersimétrica y por eso κ = +1.
- R9591, M50 con campos encendidos y sus hijas: datos guardados, no repetidos.
- Corrido: `core_price.py` (primera versión), `core_price_pass.py` y `ruff` sobre los dos. Ni pytest ni Lean.

**Quién ha leído qué**

| Pieza | Autor | Astra | Otro código |
|---|---|---|---|
| Cuerda B: signos y pasos | core-noplanes | comprobados | sí, este informe |
| Cuerda B: espinores, un lazo, índice | este informe | no consta | no |
| Sección 2, paso A | Astra | es suyo | comprobado a mano aquí |
| Sección 2, paso B | idea de Astra, escrito aquí | de acuerdo | M50 |
| Signo de 3.4 | Astra | es suyo | M50 |
| 3.2, puntos 2 a 4 (Jacobi, 3/4) | este informe | comprobado con su código | sí |
| Retículo de 3.3 (det 12, 3; raíces 40 + 16 + 16) | este informe | comprobado | sí |
| 3.2, punto 1, y 3.3, puntos 4 a 6 | este informe, a petición suya | **sin leer en esta forma** | signos, por código |
| Cierre con más lazos | nadie | **no revisado** | no |
| Secciones 4 a 6 | este informe | no consta | no |

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14740 | String B of R14682 stands: its 256 products close on spinors, the sum over commuting pairs is modular invariant because left and right carry the same shifts, the index gives 12 net 16 of SO(10), no right current survives, and it has no tachyon for radius squared at least 8 alpha' (it has one if the radius of direction 4 squared is below 2 alpha') | symbolic; numerical, 1e-14 |
| R14741 | Repaired proof of R14684: the refined trace has periods (1,-1) and (1,1), and the flow (3,-+1) pairs the two hands of every state with charge 3/2 at equal left labels, so handed matter has charge 1/2 and pays 1/6 | symbolic; flow checked on M50, 3e-11; idea of the repair by Astra |
| R14742 | A level-3 common charge with whole values on bosons exists if and only if the surface theory has a symmetry of order one or two, compatible with all products, whose twisted sector holds a purely right half-spin operator with associative, positive products | symbolic, products on the sphere; hypotheses H1 (complete inner theory) and, for one direction, H2 (the symmetry respects all products) |
| R14743 | Equivalent form: the string is spacetime supersymmetric, or is the order-two quotient of a supersymmetric one by an operation that flips its supercharge | symbolic for the spectrum and the products; M50 to 13 digits; amplitudes beyond one loop not computed |
| R14744 | The loose form 'the spin side has some half-spin operator' does not decide: in B it exists locally and mixes with others, in R9591 it returns with a quarter phase | symbolic |
| R14745 | Absence of tachyons at every inner size is neither implied by the whole common charge (M50 with fields on) nor implies it (R9591, which has no neutral size to vary) | symbolic, on stored data |
| R14746 | 'All handed matter pays the same' follows from the whole charge; the converse fails sector by sector (B) and is open when one common charge is assumed | symbolic; converse open |
| R14747 | No measurable consequence of the property was found: no equal masses, no small vacuum energy, no exclusion of B by a heavy top | heuristic |
| R14748 | VERDICT: step 3 is handed matter (three turned planes, D = 4, an observed fact) plus a separate choice, supersymmetry up to one sign, that gives the price 1/6 and that nothing observed forces | verdict |
| R14749 | The common charge is half-whole on every fermion if it is whole on every boson: proof from the refined trace alone, without products of fermions | symbolic; proof by Astra |
| R14750 | With two outer fermions traded for ten, whole charge is the same as the right side containing the even lattice L with the 40 roots of SO(10), half of E6; the spinor of charge 3/2 completes it to E6 at level one, the supersymmetric case | symbolic; roots 40 and 72 by code; the link of E6 with supersymmetry is literature |
| R14751 | The current J is forced: the 16 and 16bar of weight-one currents at SO(10) level one satisfy the Jacobi identity only with a neutral current of strength 3/4, level 3 when the operator has charge 3/2, and it carries all the inner weight 3/8 | symbolic; constant checked by code |
| R14752 | CONJECTURE: a right field that returns with a sign around every state of the spectrum is enough for the whole charge; missing: the sign respects all products and four such fields have an associative positive function | conjecture |

| R14753 | The twisted weight-one operators are local with themselves: their spin excludes the anomaly, their products are single valued, and positivity of the two-point function fixes bosonic exchange, so Jacobi holds | symbolic; hypotheses H1 and H2 |
| R14754 | Explicit products of all fields shifted by half of E6, with the ordering sign (-1)^(n_i w.l_j): local, bosonic and associative on every charge of L* correlated with the rest and with the left side | symbolic; signs checked by code on 4000 triples |

R14755 a R14759 quedan libres. **Dependencias:** R14740 de R14682; R14749 de R14685; R14741 de R14749; R14750 de R14741; R14751 de ninguna; R14742 de R14750, R14751, R14753 y R14754; R14743 y R14744 de R14742; R14745 de R11471 y R9591; R14746 de R14740 y R14741; R14747 y R14748 de R14740 a R14746 y R11820.

**Fuentes (resúmenes abiertos):** Banks, Dixon, Friedan y Martinec, [Nucl. Phys. B 299 (1988) 613](https://inspirehep.net/literature/249342). Groot Nibbelink y otros, [1710.09237](https://arxiv.org/abs/1710.09237). Lerche, Schellekens y Warner, *Lattices and Strings*, [Phys. Rept. 177](https://inspirehep.net/literature/266760): álgebras excepcionales y supersimetría.

**Mapa:** ninguna cuerda cambia de estado. B: *descartada* como mundo, confirmada como contraejemplo. Vía «24 × 1/6 = 4 como ley universal»: *descartada*; queda como propiedad de las cuerdas supersimétricas salvo un signo.

## 10. Siguiente paso

Cerrar el 1/6. No buscar más razones para él. Para la ley, trabajar con 3a: lo único que lleva a D = 4 es un dato (quark y antiquark izquierdos distintos). **La línea del 1/6 queda cerrada.**
