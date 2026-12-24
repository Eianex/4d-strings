# Contenido 28: ¿rompe la supersimetría una ecuación F de orden alto sostenida por el Fayet–Iliopoulos?

Tarea `a2cubed-28-susybreak`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. IDs propuestos R7000–R7019.
Parte de `model/opus-5.5-high` @ e2ed46ac y de `a2cubed-28` @ 4ccab8b5 (solo lectura).

**En curso: resultados parciales** (los criterios van abajo y se escribieron antes de calcular).

1. *Heuristic (aritmética).* Con M_s = 5·10¹⁷ GeV y todos los vevs iguales, el canal dominante es el de los U(1) rotos, m ≈ F/v. Pide N = 7–9 con v = 0,1, 9–13 con 0,2 y 11–16 con 0,3. **Todo F de grado ≤ 6 es demasiado fuerte**: da m_S ≥ 5·10¹³ GeV.
2. *Numerical, programa entero terminado.* **No hay ningún conjunto dentro de la paridad que cumpla a la vez** D = 0, ninguna ecuación F hasta grado 6 y ningún escalar con masa al cuadrado negativa, si las masas de W se cuentan hasta orden 5. Sigue siendo imposible si solo se prohíben las F de grado 3.
   También es imposible con masas hasta orden 6, y solo con los campos cargados. Con orden 7 el programa no terminó en 500 s: abierto.
   La razón es el signo de λ·q: el Fayet–Iliopoulos obliga a que algunos campos cargados tengan λ·q < 0, y esos no encuentran pareja. 

3. *Numerical.* **El conjunto `vacuum_degree6_24of25` no se sostiene.** Sus tres ecuaciones F de un solo término (6 vevs) dan F ≈ 10⁻⁷ a 10⁻⁴ M_s², pero V baja hasta cero en 8 de 8 sorteos con W completo hasta grado 7: un vev del conjunto se va a cero (el campo 17 en 7 de 8) y aparecen vevs pequeños (10⁻⁶ a 10⁻²) en campos que estaban apagados.
   En el punto final F = D = 0, quedan solo el Modelo Estándar y la paridad, y el H_u ligero sigue siendo el del top. Es decir: la supersimetría vuelve.
4. *Numerical.* Desde 20 puntos al azar con los 67 campos y W completo hasta grado 8, V baja siempre: 4 llegan a cero exacto y los demás siguen bajando despacio (V < 4·10⁻¹⁵, sin punto estacionario). No ha salido ningún mínimo con F ≠ 0.

---

# Criterios, escritos antes de calcular

**Notación.** A = campos neutros con vev, x_i = |v_i|². N = grado del término de W; F de ese término lleva N − 1 vevs. «Orden» es siempre una cota inferior con coeficientes genéricos.
Unidades: vevs en 1/√α′, como en `a2cubed_solve.py`. Escala de masas M_s = 5·10¹⁷ GeV; se repite la cuenta con 1/√α′ = g_st M_P/√2.
q_j = vector de cargas rotas del campo j. X = campo apagado cuya ecuación F no se puede anular.

**1. Aritmética.** F = c v^(N−1) M_s². Gravedad: m = F/(√3 M_P). U(1) roto: m² = λ·q_j con λ·q_i = −∂V/∂x_i para i en A, de orden F²/v². Ventana: 10¹⁰–10¹³ GeV; objetivo 2·10¹¹–3·10¹¹ (protón y fuerzas a la vez).
N_req(v) es el N mínimo que entra por el canal dominante. Un término de grado menor que N_req(0,1) se llama «demasiado fuerte».

**2. Mínimo local.** A orden dominante V = Σ_X |F_X|² sobre D = 0, con las masas de W por encima. Hay mínimo local si y solo si, a ese orden:
 (a) D = 0 exacto con todo A encendido, rango 11, nada más que SU(3) × SU(2) × U(1)_Y, como mucho un miembro de cada doblete oculto;
 (b) existe λ con λ·q_i = −∂V/∂x_i en todo A (punto crítico en las direcciones planas en D);
 (c) la segunda variación de V en las direcciones planas de A no es negativa; las que queden en cero se cuentan como módulos sin fijar;
 (d) todo campo apagado j, neutro o con carga, par o impar, tiene λ·q_j ≥ 0 o una masa de W mayor que |λ·q_j|^(1/2).
*Pasa* con (a)–(d) y además: sin término de W ni ecuación F de un término por debajo de N_req; H_u del top sin μ a todo orden de W; todos los pares extra con masa hasta orden 8. *Pasa débil* si falta una masa de par o el orden es menor que N_req pero (a)–(d) valen.
El punto (d) incluye los campos del Modelo Estándar: un escuark o esleptón ligero con λ·q < 0 *falla*.

**3. Búsqueda.** Programa entero con λ como incógnita: λ·q ≤ 0 en A, ≥ 0 fuera (o con masa), más las condiciones de 2. Los términos de W se añaden como cortes por orden creciente. Un «imposible» solo cuenta si el programa termina, y vale para las condiciones escritas, no para el modelo.
Se empieza por `parity_light_higgs_31`: se dice a qué cara va V al minimizar en su politopo. Después, el mejor conjunto se minimiza en números (V entero, campos apagados incluidos, coeficientes genéricos, 3 sorteos).

**4. Términos blandos.** Signo de λ·q para Q, u, d, L, e, H_u y los pares; suma sobre cada término permitido. Gauginos: ¿hay F_S, o mensajeros con masa y con F a la vez? μ: orden mínimo de X̄ H_u H_d v^k en K. Sextete y triplete: orden de su masa contra m_S.
Se compara con: protón 2·10¹¹–2·10¹² GeV, fuerzas ≤ 3·10¹¹ GeV, higgsino > 100 GeV.

**5. Lo que queda.** V en unidades de M_s⁴; dependencia de V en Re S con FI ∝ 1/Re S; si W = 0 en el vacío no hay cancelación posible de V en supergravedad sin otro término, y se dice cuánto W haría falta. No se da por resuelto ni el dilatón ni la constante cosmológica.

**Parada.** Un «no» vale con su razón: sin λ posible, F de un término siempre de orden bajo, o V que baja hasta F = 0 dentro de la cara.
