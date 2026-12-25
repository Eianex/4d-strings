# ¿Alguno de los modelos de det 192 protege el protón con una simetría exacta?

`opus-5.5-high`, tarea det192-filters, 2026-12-25. IDs propuestos R7410 a R7419.

# Criterios, escritos y subidos antes de calcular

**Entrada.** Todas las entradas (2, 2, 10/3) de `data/index_audit.json` (R6412): N = 1, tres familias netas, cargas enteras. No se
buscan redes ni desplazamientos nuevos. Lo que se diga vale para esas entradas; la lista guardó una sola vez los contenidos repetidos.

**Qué es una simetría aquí.** Un carácter χ del grupo de etiquetas exactas: las 22 cargas p, el momento derecho P_R en E6* (el giro derecho
escrito como desplazamiento de E6) y el momento H, módulo las relaciones de los osciladores ∂X bajados. W es (0; 0; 1,1,1).

**Adaptaciones respecto a a2cubed-filters-91** (@ ee601730):

1. *Color y débil son diagonales* de dos factores de nivel 1. χ tiene que valer 0 en las seis raíces simples de las dos mitades. Así conmuta con el
   Modelo Estándar y sobrevive a los vevs que unen las mitades. Un elemento que solo gire una mitad no cuenta.
2. *La rotura se come estados.* De los pares se descuentan las raíces rotas, con su carga bajo χ: con W neutro no cambian el neto; con W cargado sí.
3. *Neto con fases.* Para cada tipo: número con fase j menos número del conjugado con fase w − j. Familias: tres con **una** sola fase en Q, u, d, e y L;
   el resto, cero (todo par extra puede pesar). H_u y H_d: fases w − Q − u y w − Q − d; e y L compatibles con Q, d (Yukawas). μ puede estar permitido o no.
4. *Hipercarga.* Los caracteres se cuentan módulo la propia hipercarga (y con ella el centro del Modelo Estándar).
5. *D = 0* con los 22 Cartan y **todas** las raíces, incluidas las que rompen las mitades, el término de Fayet-Iliopoulos y solo singletes invariantes bajo χ.
   Pasa si quedan exactamente 12 generadores. «Sí» es numérico (residuo < 1e-12); «no» es una búsqueda, salvo que un programa lineal lo excluya.
6. *Fuerzas*, como en det192-tests: un lazo, masa propia por copia, fallo ≤ 0,5. Con Z₃ protectora el color puede bajar a 2,5 TeV; con paridad sola, Q, u y d ≥ 10¹⁶ GeV.
7. *Top*: acoplo cúbico Q u H_u permitido por todas las reglas, con Q, u y H_u en las fases ligeras de χ.

**Órdenes.** 2 y 3 completos. 6 como producto de una paridad y una Z₃ que ya cumplan 3. Otro orden solo si la fase de W lo permite.

**Clases que se buscan** (w = W, m = H_uH_d, x = L H_u, t = QQQL):
paridad de materia (orden 2: prohíbe udd, QLd, LLe, L H_u); trialidad bariónica (orden 3, w = m = x = 0, t ≠ 0); B + L − 2Y (orden 3, prohíbe udd, QQQL y
uude, con neto de singletes cargados N = +3 de la fase que da L H_u N); hexalidad (paridad × trialidad); y las R (w ≠ 0) por separado.

**(a)** Z₃ exacta (trialidad, o B + L − 2Y con N = +3) con top, D = 0 y fuerzas en el mismo carácter. **(b)** solo paridad con lo mismo. **Hexalidad** aparte.

**Pregunta de la fase de W.** Primero a mano: qué fases puede tener W. Si hay un elemento con 3w ≠ 0, se comprueba en todas las entradas.
Hay dos clases de elemento: los que son caracteres de las etiquetas, y los que además mueven la red izquierda (g_L; g_R). Los segundos se miran con una
condición exacta sobre V (Kac), no sobre los campos.

**Controles.** El espectro publicado de 26:1055 (det192-check); 28:684 (det192-36-1527); y un contenido de a2cubed con simetrías publicadas pasado
por el mismo contador de netos. Además, cada relación usada debe anular los acoplos cúbicos permitidos: Σ χ = w en todos.

**Segundo motor** para los supervivientes: espectro con `det192_check_spectrum` y órdenes de las masas de los pares.
Un negativo limpio, con su alcance exacto, es un resultado.
