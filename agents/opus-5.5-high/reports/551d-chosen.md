# 551D40AD725A: números elegidos contra cantidades medidas, en un punto certificado

Tarea `551d-chosen`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7610 a R7619 (solo propuestas). Un solo código. Los criterios de abajo se escribieron y subieron antes de calcular.

(Informe en curso: el resultado se escribe arriba cuando lo haya.)

# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `reports/local-tuned-higgs.md` (sección 5, R7326), `reports/chosen-review.md` (la cuenta de 13 y sus reglas), `reports/551d-su3.md` (regla W → −W), `reports/b565-degree9.md` (formato `check`, continuación de grado, orden consistente), `scripts/tuned_higgs_551d.py`. No se ha lanzado ningún cálculo.

**Punto de partida.** El punto de R7326: 551D40AD725A, paridad de materia, carácter 39, conjunto de `data/a2cubed_filters_walks2.json`, W hasta grado 6, semilla del paseo.

**Certificado.** Un punto solo se informa si, con 113 bits (`sharp` y `fine` de `su3_551d_walk.py`), V < 1e-50, cada ecuación F y D queda por debajo de 1e-9 de la suma de los módulos de sus términos, y están rotos todos los U(1) y todos los generadores ocultos que el conjunto pretende romper. Las masas se cuentan a orden consistente con W (masas con ≤ k−2 vevs, Yukawas con ≤ k−3, cuatro campos con ≤ k−4 a grado k) y una masa cuenta si pasa de 1e-12 y de 10 √V. Lo que no cumpla esto se llama «sin certificar» y no entra en la cuenta final.

**Continuación 6 → 10.** Grado a grado (7, 8, 9, 10), con al menos tres sorteos de los coeficientes nuevos y al menos seis arranques por sorteo y grado (el punto, el punto con campos apagados encendidos a 1e-5–1e-3, y puntos movidos por el conjunto plano). «Sigue» si hay un cero certificado a grado 10 a menos de 0,05 (mayor cambio de un vev) del de grado 6 o con el mismo soporte salvo campos con vev < 1e-3. Si no sigue, se da el más cercano certificado a grado 10 y su distancia. Si no aparece ninguno a grado 10 se informa el mayor grado alcanzado; eso es «no encontrado», no «obstruido». Obstruido solo con una ecuación de un solo término (exacto).

**Coeficientes.** Exactos: los cúbicos y los cuárticos que dé el método de `higher_couplings` con la fase de `twist_phase` (los que ese método cubre; se dice cuántos de cuántos). Todo lo demás al azar con módulo entre 1/3 y 3 y fase libre, y se dice. Si poner los exactos mueve el punto, se resuelve otra vez y se certifica.

**Las 13 cosas medidas** (lista de `chosen-review`, sin cambios) y su umbral:
1. grupo SU(3) × SU(2) × U(1) sin romper, nada más sin romper que afecte a la materia ligera, tres familias netas;
2. cargas eléctricas enteras en todo estado sin color;
3. un solo par H_u, H_d ligero: μ ≤ m_S (el m_S que se use en 4 a 7). Si μ sale mayor y hay que cancelarla, pasa pero suma 1 a N;
4 y 5. las dos relaciones entre las tres intensidades: fallo ≤ 0,5 en 1/α, un lazo con el desplazamiento de dos lazos, umbrales de cuerda sin cambiar (se dice de qué contenido son);
6. protón, dimensión 5 (QQQL y uude, directos y por intercambio de tripletes, separados por sabor: el canal con u, d, s): ritmo ≤ límite con el mismo m_S que las fuerzas;
7. protón, dimensión 6 (tripletes de color escalares y bosones pesados): ritmo ≤ límite;
8. todos los pares extra con masa: con color > 2,5 TeV, sin color > 1 TeV;
9. top: y_t(M_s) ≥ 0,4 con el peso real del H_u ligero;
10. tres quarks up con masa: charm/top ≤ 0,03 y up/top entre 1e-7 y 1e-3 (medido: unos 7e-6 a alta energía; se admite un factor 100);
11. bottom/top entre 1e-3 y 0,1 (si no, se da el tan β necesario y pasa si tan β ≤ 60);
12. tau/bottom entre 0,1 y 10;
13. tres neutrinos ligeros: el más pesado entre 0,03 y 0,5 eV, ningún otro estado neutro ligero que se mezcle con ellos por encima de 0,1. Se dice el mecanismo (Majorana por singletes pesados, Dirac, operador de Weinberg).
Se dan además, sin contar en M: charm/top y up/top por separado, strange/bottom, down/bottom, mu/tau, e/tau, y el tamaño de las mezclas si sale.

**Sorteos.** Al menos 100 sorteos de los coeficientes no exactos por punto. Para cada cosa, fracción de sorteos que pasa; M del punto = el mayor número de cosas que pasan a la vez en al menos el 5 % de los sorteos (y se da también con el 50 %). Una cosa no calculada no cuenta como pasada.

**N (números elegidos).** Tres comunes: acoplo de la cuerda, m_S y el ajuste de la escala electrodébil. Más: cada masa de par puesta a mano (lectura libre: cualquier valor; lectura estricta: hasta diez veces la calculada; se dan las dos), μ si se cancela, cada dirección plana cuyo vev se elige *para* pasar una cosa (un descenso con d metas activas cuenta d, como mucho el número de direcciones planas), y cada coeficiente no exacto que haya que fijar a un valor especial (fuera del intervalo 1/3 a 3 o con cancelación de más de un factor 10). Las elecciones discretas (contenido, carácter, conjunto) se anotan aparte.

**Fuerzas, dos columnas.** (a) con las masas de los pares calculadas en el punto; (b) con masas elegidas, el menor número que deja el fallo ≤ 0,5, en las dos lecturas. m_S libre entre 1e3 y 1e12 GeV, y aparte restringido a lo que pida el protón.

**Descenso conjunto.** Coste = suma, sobre las cosas 3 a 13 que fallen, de la distancia al umbral en unidades logarítmicas (en 1/α para las fuerzas), mediana de 12 sorteos fijos. Gradiente por diferencias proyectado sobre las direcciones planas, resolviendo otra vez en cada paso; no se acepta un paso que pierda el top, una masa o suba un vev por encima de 0,6. Al menos 3 arranques. Cada punto que se informe, certificado como arriba.

**Naturaleza de cada fallo.** *Experimental*: la cosa falla en todo punto certificado alcanzado y además hay un argumento exacto (regla de selección, rango genérico) de que no puede pasar en el conjunto. *Matemático*: inconsistencia (el punto no es un cero, serie fuera de control con vevs > 0,6, obstrucción de un término). *Del punto*: el rango genérico o la cota con masas libres lo permiten y la cantidad se mueve por el conjunto plano. Sin argumento exacto, un fallo se llama «del punto, no resuelto».

**Veredicto.** *Candidato*: un punto certificado a grado 10 pasa las 13 en al menos el 5 % de los sorteos (pide un segundo código). *Abierto*: hay punto certificado, falla alguna cosa y ninguna es experimental ni matemática en el sentido de arriba. *Apartado*: solo con un fallo experimental o matemático demostrado. «No encontrado» no es «imposible».

**Comparación.** Una tabla con B565D9970A05 clase 18 (números de `chosen-review` y `b565-degree9`, sin recalcular salvo que se diga).

**Límites conocidos de antemano.** Un código, un autor; coeficientes de grado ≥ 5 al azar; umbrales de cuerda de otro contenido; métrica de Kähler canónica; supersimetría rota a mano con m_S. Un proceso, nice 10, ≤ 2,5 GB.
