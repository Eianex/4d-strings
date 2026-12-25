# E16B8B00F3E2: coeficientes exactos de W y el margen de una ecuación

`opus-5.5-high` (Fable 5.2), tarea e16b-couplings, 25 de diciembre de 2026. IDs propuestos R7550-R7559 (solo propuestas).

*(El resultado se escribe encima de esta sección cuando esté calculado.)*

---

# Criterios, escritos y subidos antes de calcular

**Pregunta.** En E16B8B00F3E2 (`wide:41:0:1`), con la Z₄ᴿ limpia de `local-z4r-e16b` @ 5fdf7211, el recuento da ecuaciones − direcciones ≥ +1 en todo subconjunto de vevs, con coeficientes genéricos.
¿Cambia ese +1 al poner los coeficientes cúbicos y cuárticos exactos de W (método `higher_couplings`, R7230-R7234)?

**Leído antes.** El informe de la hermana (R7440-R7446) y el de `higher-couplings`. Sé ya que los soportes que activan las ecuaciones en su certificado tienen de 9 a 13 vevs: los términos de 2 y 3 vevs
son solo una parte de su tabla. No he calculado todavía ningún coeficiente de este contenido.

**1. Controles del método en este contenido.** Todos deben pasar antes de usar un solo número:
* (a) red covariante unimodular; fases de N y álgebra del sector T con solución única;
* (b) simetría gauge (identidad de Ward con todos los generadores, incluidos los dos SU(2) ocultos) de los cúbicos < 1e-8 y de los cuárticos < 1e-5; control de sensibilidad: un signo cambiado debe romperla;
* (c) cada cuártico independiente de la imagen, la posición y la dirección a momento cero: dispersión < 1e-5; cruce de canales con cuatro T < 1e-5 (sin relajar tolerancias; se sube el corte de la suma de red);
* (d) módulos de los cúbicos iguales a los de `a2cubed_couplings.py` donde ese programa los dé.
Si la identidad gauge de los cuárticos falla solo en ecuaciones con cuatro T (el problema de signos del contenido 2), se dice, se listan los términos del recuento con cuatro T
y sus **signos** se tratan como desconocidos (los módulos y los ceros sí valen). Cualquier otro fallo para el trabajo.
Los cuárticos se calculan todos (hace falta para la identidad gauge), no solo los del recuento.

**2. Qué decide.** Para los dos casos γ0 y γ2 (y los 8 conjuntos si no cuesta):
* lista de los términos X S² y X S³ (X ecuación, S vevs) con su valor exacto; cuáles son cero (|λ| < 1e-5);
* **recuento repetido** con el programa de la hermana, quitando de la tabla y de la búsqueda a cualquier orden los monomios que son cero exacto; los términos de grado ≥ 5 siguen genéricos;
* **rango**: en los subconjuntos de menor exceso, rango del jacobiano de las ecuaciones activas con los coeficientes exactos frente a coeficientes al azar con los mismos ceros (numérico, tolerancia 1e-6 relativa),
  y condición de Bernstein rehecha con los términos que quedan.
*El margen cae* si algún subconjunto que cumple todos los cortes de la hermana (D = 0, rango 11, masas, rangos 3) queda con ecuaciones ≤ direcciones, o si el rango de las ecuaciones activas
baja en uno o más respecto al genérico. *No cae* si el mínimo sigue en +1 y el rango no baja. *Indeciso* si la búsqueda no termina o si el resultado depende de signos de cuatro T sin fijar.
Se dirá expresamente cuántos de los soportes mínimos del certificado dependen de términos de grado ≤ 4: si son pocos, el resultado «no cae» es débil y se dice así.

**3. Si cae.** F = D = 0 sobre los vevs invariantes con todos los generadores, V < 1e-50 en precisión cuádruple (`fine`, `sharp`), recuento de masas y rangos en ese punto, y los doce puntos.
Los términos de grado ≥ 5 no están calculados: un vacío así sería «con W exacto hasta grado 4 y genérico por encima», y se dice.

**4. Si no cae.** Decir con qué podría caer a grado ≥ 5: qué ecuaciones y qué términos (los de un solo término, los de la regla barata de ceros), y cuánto costaría calcularlos.

Presupuesto: cuatro horas. Un proceso, `nice -n 10`, menos de 2,5 GB.
