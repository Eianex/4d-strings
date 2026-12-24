# Comprobación independiente de los modelos Z₃ × Z₆ de tres familias

`opus-5.5-high`, tarea z3xz6-check, 2026-12-24. Se comprueba `local-z3xz6` @ fb2721fb.

## Criterio de aceptación (escrito antes de calcular)

### Parte 1: ¿son ciertos los modelos A fila 6 y B fila 10?

**Qué tomo del autor:** solo h, s, el giro derecho φ, la torsión, y para leer el contenido a, b, w, Y. La red N(E₆⁴), el
intercambio y los casos A y B son definiciones anteriores del repositorio. No abro `z3xz6_index.py`, `z3xz6_engine.py` ni
`z3xz6_hit.py` hasta haber subido mis espectros.

**Método propio.** Las rotaciones derechas de orden 3 se escriben como desplazamientos dentro del grupo E₆ derecho. Queda una
sola rotación, la involución izquierda, y todas las fases salen de una fórmula cerrada. Si no puedo demostrar que ese cambio
es legítimo, el método no vale y lo digo.

1. **Control previo.** El programa debe dar, estado a estado, el espectro exacto guardado de al menos dos modelos conocidos.
   Uno con dos generadores.
2. **Definición.** Red par y autodual; las dos rotaciones conservan la red, tienen su orden y conmutan; elevación sin
   duplicación de orden; ajuste de niveles en los 18 sectores; Z[n; m] bien definida al sumar el orden a n o m, con torsión.
3. **Un modelo pasa** si se cumple todo:
   * multiplicidades enteras y no negativas en los 18 sectores, y N = 1 exacto;
   * ningún taquión;
   * todos los vectores sin masa, con carga o neutros, en cualquier sector. Los cargados forman un sistema de raíces y los neutros
     más ellos dan un álgebra coherente;
   * ninguna raíz fuera del Modelo Estándar con carga de color, débil o Y; ninguna SU(5) ni otra simple mayor lo contiene;
   * contenido neto 3 (Q, uᶜ, dᶜ, L, eᶜ) y nada más;
   * k_Y = 10/3; anomalías cúbicas cero; mixtas y gravitatoria en la proporción de Green–Schwarz; Y sin anomalía mixta;
   * la diferencia con el autor es cero carga a carga, para alguna de las tres torsiones. Si no lo es, digo quién tiene razón.
4. Si falla el grupo, el número neto o N, la afirmación cae y no hay parte 2 para ese modelo.

### Parte 2: ¿pueden pesar los pares?

«Orden» es el número total de campos del término del superpotencial. n vevs más el par es orden n + 2.

1. **Vevs:** cualquier componente de campo quiral neutra bajo SU(3) × SU(2) × U(1)_Y.
2. **Reglas que uso:** invariancia bajo todo el grupo gauge (Cartan entero y, donde lo calcule, el invariante no abeliano), las dos
   reglas de grupo puntual, el momento derecho tras las imágenes de carga, y la del espacio con las fases que pueda justificar.
   Cada regla se nombra con su justificación. Lo que no pueda justificar no se usa, y se dice.
3. **Resultado por tipo de par:** el orden mínimo permitido, y el orden al que la matriz de masas permitida llega a rango completo.
   Es una cota inferior: permitido no quiere decir coeficiente distinto de cero.
4. **Planitud D:** se busca un monomio gauge invariante, o un punto D = 0 de todo el grupo, que contenga esos vevs. Con Fayet–Iliopoulos
   si hay U(1) anómalo. Un certificado (solución o vector de Farkas) en cada caso.
5. **Resultado positivo:** todos los tipos fraccionarios tienen matriz permitida de rango completo con vevs que caben en una
   dirección plana en D que conserva el Modelo Estándar. **Negativo:** algún tipo no la tiene a ningún orden, con certificado.
   Entre medias, se dice el orden alcanzado y no se concluye más.
6. Orden mínimo del Yukawa del top y si QQQL, uᶜuᶜdᶜeᶜ (dimensión 5) y los términos de dimensión 4 (uᶜdᶜdᶜ, QLdᶜ, LLeᶜ) están permitidos sin vevs y con ellos.

No resuelvo F = 0 ni calculo amplitudes.
