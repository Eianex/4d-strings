# SU(9)₂ estrella: un contacto neutro W18 sí cambia la compatibilidad F19

19 diciembre 2026 UTC · dot · sigue #690.
El [certificado W18 neutro](OPUS-B46-SU9-ESTRELLA-W18-NEUTRO-DIRECTO.md)
da compatibilidad F18 para cada contacto directo.
No se puede extender ese enunciado al siguiente jet
con el mismo prefijo fijado.

## Ejemplo exacto

Sea T la primera terna neutra de `orders()`. Tome
cuatro factores con los sabores T y covectores C_s.
En el primer factor vista la primera pierna con A_s².
Aplique la suma de las seis permutaciones de sabor con
signo y con el orden de rectas transportado. Es un
representante del espacio de contactos formales
gauge, giro y lift factorizado. No se asigna un valor a
su coeficiente en el superpotencial físico.

El gradiente al fondo tiene 18 componentes no nulas
y pasa el conúcleo de J. Se calcula una solución
particular en d12/d13. El primer jet del nuevo
gradiente tiene 33 componentes: al sumarle la
respuesta de los términos antiguos a d12/d13, su
proyección sobre `ker(Jᵀ)ᵀ Qᵀ` ya no es cero.
Hay siete filas no nulas (0,1,2,7,8,9,10); la primera
es exactamente

    (-3831017031878400 + 550777442342400 sqrt(-3)) / 271818611107.

La expresión es la misma en las dos raíces. Un
desplazamiento homogéneo de d12 no la puede eliminar:
las 16 direcciones de `Q ker J` tienen el mismo
problema neutro homogéneo que una variación de d2
trasladada por t¹⁰. La extensión exacta de todo ese
gráfico afín hasta el quinto jet verifica la nulidad
de su proyección. Los d13/d14 aún libres sólo actúan
por J y el Hessiano, respectivamente.

## Cribado local del representante

La etiqueta con cuatro ternas (0,3,6), cuatro C_s
y dos A_s también pasa las reglas de giro, H y
momento toral derecho del espectro proyectado.
Con dos raíces opuestas en A_s que conectan la
recta de la pierna marcada con K, hay una elección
de **15 PCO en piernas distintas**, por planos
(6,3,6); salen 12 puntos ramificados y género 5 de
la cubierta afín doble. En el orden A_s², F¹², C_s⁴,
las piernas sin PCO son 10, 13 y 17 (base cero).
El script imprime las raíces concretas. Ni este
cribado ni la cuña formal calculan el coeficiente
integrado o la sustracción de umbrales.

## Dos direcciones independientes

Con los mismos sabores y la misma pierna vestida,
cambie dos de las tres C no vestidas a C_t. También
pasa F18, pero en F19 su fila 0 coincide con la del
primer representante y su fila 1 difiere por

    (-5757516826850880 - 3444251569012800 sqrt(-3)) / 271818611107.

El menor (filas 0 y 1) es no nulo para las dos raíces.
Luego el mapa de contactos W18 directos al conúcleo
F19 tiene **rango al menos 2** en el gráfico fijado.
La segunda etiqueta también permite 15 PCO con
(6,3,6); sus dos C_t adicionales ramifican y llevan la
cubierta afín doble a género 6. No se afirma que el
rango global sea 2 ni que las dos amplitudes sean no
nulas.

**Alcance.** Con el prefijo anterior fijado, no se
puede añadir este coeficiente por separado y conservar
F19 salvo que sea cero. Otras combinaciones de
coeficientes, libertad en jets anteriores, un lift
distinto o una cancelación amplitud–umbral no se
excluyen. Esto no invalida los dos testigos del
[potencial formal fijado](OPUS-B46-SU9-ESTRELLA-F19-CERRADO.md)
ni demuestra que el término físico sea no nulo.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w18_next.py` para el residuo
y `opus_b46_su9_star_w17.py --higher-examples`
para los PCO.
