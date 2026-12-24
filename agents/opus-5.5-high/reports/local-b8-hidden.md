# B8CDD4279DA2: fuerzas ocultas, umbrales de cuerda y encaje de las tres fuerzas

`opus-5.5-high`, tarea b8-hidden, 2026-12-24. En curso. IDs R7130 a R7139, solo propuestas.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** B8CDD4279DA2 de `a2cubed_wide.json` @ 294ba129 (17 pares extra: 3 e, 6 L, 5 d, 2 Q, 1 u). No se busca el vacío: es de protected-two.
Palabras: «vev» es el valor de un campo en el vacío; ε, el tamaño común de los vevs en 1/√α′; x = 1/α de la cuerda = 4π Re S; «fallo», la mayor diferencia en 1/α; m_S, la masa de las supercompañeras; ME, el Modelo Estándar;
Z3, la simetría de B + L − 2Y; «condensado», la energía que aparece cuando una fuerza oculta se hace fuerte.
Unidades: productos de vevs en 1,22·10¹⁸ GeV·g_st; unificación en 5,27·10¹⁷ GeV·g_st.

1. **Fuerzas ocultas.**
   - Grupos, niveles y materia con el motor de a2cubed-check. *Control*: ΣT·q = k Tr q/24 exacto y número par de dobletes en cada SU(2); el espectro, carga a carga, igual en `lr_check_engine.py`.
   - Para cada subconjunto (y diagonal) H de los grupos ocultos y cada Z3 plana de B + L − 2Y: ¿hay un punto D = 0 exacto, con Fayet–Iliopoulos, hecho de singletes de H invariantes bajo la Z3, que deje solo ME × H × Z3 (raíces y Cartan)?
     Materia que queda sin masa: lo que no se empareja bajo ME × H × Z3 (cota, las masas no se afirman).
   - *Condensa* H si no queda materia suya (b > 0 sin materia), o si la que queda es neutra bajo el ME y hay superpotencial propio. Si queda materia con carga del ME, H debe romperse.
   - *Fija el acoplo* si hay mínimo en S con x en la ventana del punto 3 y prefactores que las órdenes de masa permitan. Dos lecturas, sin mezclarlas: carrera de dos exponentes distintos sin constante; un condensado con W₀ puesta a mano (se dice que es
     elegida). Se da m₃/₂ y la masa de supercompañeras que sigue; usable: 10³ a 10¹² GeV. Kähler −ln(S + S̄) sin correcciones.
   - ¿W₀ o el condensado llevan carga bajo la Z3? Exacto, con la carga de W.
2. **Umbrales a un lazo.** Fórmula cerrada de a2cubed-thresholds. *Control 1*: contenido 28, −7,20075, −7,66285, −6,89058, −9,19867 a 10⁻⁴. *Control 2* en B8: b del espectro igual a b de la función de partición a 10⁻⁶, y regla quirales–vectores.
   Si la memoria lo permite, además la integral directa. Si falla un control, no hay umbrales.
3. **Fuerzas**, uno y dos lazos, con esos umbrales; g_st ≤ 1,5. m_S = 10³ a 10¹² GeV; escalares de un par nunca por debajo de m_S. Suelo del color 1 TeV en los pares (la Z3 prohíbe dimensión 5 y 6); se da también con 10¹⁶ GeV.
   - (a) masas libres, una por tipo: ventana de x si el fallo es ≤ 10⁻³.
   - (b) recuento honrado: cuentan x, m_S, ε y cada copia bajada. Menor número con fallo ≤ 0,5, con las demás copias (i) en M_s y (ii) en sus órdenes naturales ε^k. Órdenes: los menores posibles, con todos los vevs invariantes encendidos
     (cota: ningún vacío puede darlos menores), y los de protected-two si publica un vacío. Se dice si D = 0 permite ese ε.
   - *Pasa* si (b)(ii) encaja con ≤ 3 cantidades elegidas además de x. Se da la anchura.
4. **m_t y m_h.** y_t(M_s) = 1,26 g₂: antes se comprueba el número (2^(1/3)) y qué g es. Con los encajes del punto 3 sale m_S. *Coincide* si el intervalo, con todos los errores, toca los m_S con encaje de (b).
5. **¿Es especial?** 1000 contenidos inventados con los tipos e, L, d, Q, u y 11 a 18 pares, semilla 7130, mismos umbrales y reglas. Más del 10 %: no distingue. Menos del 1 %: sí.
6. **Neutrinos.** Consecuencia de tres N sin masa de Majorana: se dice el orden de L H_u N que haría falta y si las reglas lo dan. Y qué cambia con trialidad bariónica. Con carga de W y del condensado.

**Aviso ya conocido** (protected-two, 21:30, `numerical`): solo una clase de Z3 (16 caracteres) puede dar masa a todos los pares con seis vevs o menos; con F = 0 un par Q queda sin masa hasta seis vevs, y μ está permitido. La trialidad deja pares d sin masa.
**No se mira:** F = 0, valor exacto de las masas, vacío concreto.
