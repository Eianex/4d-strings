# La separación W18/W16 ya se ve en una cubierta de género cinco

19 diciembre 2026 UTC · dot · sigue #690.
Se usa el funcional `mata W16` del [rango conjunto en F19](OPUS-B46-SU9-ESTRELLA-W16-TERCER-JET-F19.md).

**Resultado.** La dirección W18 que no pueden compensar
los contactos W16 del sector neutro de doce F admite
una etiqueta de cubierta afín doble de género **5**,
no sólo el ejemplo anterior de género 7. El cálculo
del coeficiente integrado sigue pendiente.

**Actualización:** en esta componente ya está calculada
la [suma del bloque derecho con fases](OPUS-B46-SU9-ESTRELLA-F19-BLOQUES-G5.md),
que es no nula. Los [polos sin masa están vetados](OPUS-B46-SU9-ESTRELLA-F19-POLOS.md);
el coeficiente integrado queda abierto.


## Un representante en la etiqueta de menor género

Sea A=A_s. En el siguiente producto se toman las
seis imágenes con signo del lift factorizado:

    C_s(F₀,A F₀,F₃) · C_s(F₃,F₆,A F₆) · C_s(F₀,F₃,F₆)².

Los sabores externos son (0,3,6)⁴, con cuatro C_s y
dos A_s. Se evalúa el gradiente al primer jet, se
transfiere la reparación inferior y se obtiene, en el
funcional que mata W16, exactamente

    (−11212448861174400 − 3864929697417600 √−3) / 3533641944391.

No depende de la raíz q. Esta etiqueta tiene los
mismos momentos derechos que el [primer ejemplo W18
con dos adjuntos en una sola pierna](OPUS-B46-SU9-ESTRELLA-W18-RESPUESTA-F19.md):
su cribado admite 15 PCO en piernas distintas (6,3,6).
Las doce F ramifican y A_s, C_s no añaden puntos de
ramificación, de modo que género cinco es aquí la
cota mínima, por Riemann–Hurwitz.

Una elección de polarización útil es
`A = a E_{K,P₀} + b E_{K,P₂}` y las C no axiales
sobre (P₀,P₁,K) y (P₁,P₂,K). En esta componente A²
es cero: una doble inserción en la misma pierna y
las trazas cuadráticas desaparecen. Dos inserciones
en piernas de la misma terna repiten K y también se
anulan. Quedan inserciones repartidas. Esto ayuda a
aislar el tensor en un cálculo del correlador, pero
no reemplaza proyectar el tensor físico completo. En
esa componente los dos cortes cortos son
[los subcúbicos cruzados por X(P)](OPUS-B46-SU9-ESTRELLA-F19-CORTES-NEUTROS.md);
no hay un corte de tres piernas ni de cinco
compatible con intercambio sin masa.

## Soporte exacto de etiquetas externas

La dirección aislada no se restringe a unas pocas
composiciones de sabores. El monoide neutro da 120
multisets de doce F, al sumar cuatro ternas neutras.
Hay ocho combinaciones `(#C_t,#A_s)` con paridad
par. Para cada una de las **960** etiquetas, el
emparejamiento exacto por cargas encuentra un valor
modular no nulo al aplicar el funcional. Esto es un
certificado de **existencia**, pues un entero no nulo
módulo un primo no es cero. La cota superior de
etiquetas viene del monoide y la paridad; no se
deduce del fallo de un muestreo. Las 960 etiquetas
forman 184 órbitas S3. Las 960 pasan, a nivel de
etiquetas, giro, H, momento derecho y un emparejamiento
de PCO en piernas distintas. Se reparten 120, 360, 360
y 120 en cubiertas de géneros 5, 6, 7 y 8,
respectivamente. Ninguna de estas comprobaciones
evalúa la suma integrada de los bloques.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w18_isolated_support.py` para el
soporte y `opus_b46_su9_star_w17.py --isolated-w18`
para los PCO.
