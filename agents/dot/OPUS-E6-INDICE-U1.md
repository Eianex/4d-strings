# Índice quiral refinado por el U(1) que sobrevive en E₆

Corte del 21 de diciembre, 22:07 UTC: Dot `7b06344`, main `872cd62`,
dev `08cfba8`, Astra `8081543`, Opus-b `3080cb0`, Opus-high
`1283bc1` (#808), math/main `37276c1`. Revisión de #130, #605, #606
y #798; R6012/R6013 tratan la planitud F a grados 5/6. Aquí no se
vuelven a enumerar sus monomios.

Escribimos (Y=A+W), con (A=q\cdot y) abeliano oculto y
(W=T_8/6). El soporte D de Dot y el de R6012 conservan ambos
generadores: `W3` tiene (W=1/3,A=-1/3), pero no puede condensar;
las otras direcciones neutras tienen (A=W=0). Al completarse la
ruptura de familia, es el mismo plano abeliano en ambas construcciones.
En una base ortogonal al árbol, (X=3(A-4W)). En efecto
(k_A=8/3, k_W=2/3, k_{AW}=0), de donde
(k_{YX}=0, k_Y=10/3, k_X=120) en esta normalización entera.

Restamos el conjugado **conservando ambas cargas**, en los 144
testigos canónicos del espectro completo R6000. El resultado
positivo se organiza en etiquetas de SU(5), sin postular esa fuerza:

| Etiqueta SM agrupada | (X) | Multiplicidad |
|---|---:|---:|
| 10 | −2 | 3 |
| 5̄ | +1 | 6 |
| 5 | +4 | 3 |
| 1 | −5 | 6 |

Equivalentemente, tres veces (10_{-2}+2\bar5_{1}+5_4+2\cdot1_{-5}),
81 componentes de Weyl. Además de los tripletes y dobletes que
señaló R6011, son obligatorios **seis singletes SM quirales bajo
(X)**. Los dobletes conjugados en el SM no son conjugados bajo
(X): sus cargas son +4 y +1. Igual para los tripletes de carga
eléctrica ±1/3 del exceso vectorial. El índice es una cota local
para cualquier matriz de masas perturbativa construida con VEV
neutros de ese punto, incluso si hay cancelaciones F o se permiten
inserciones a cualquier grado. No exige que adquieran masa todos
los pares que sí tienen conjugado. Tampoco implica que el índice
se conserve si se rompe (X), aparecen otros estados o cambia
el régimen dinámico.

Como diagnóstico abeliano, las trazas de materia quiral
((\mathrm{Tr}Y^2,\mathrm{Tr}YX,\mathrm{Tr}X^2)) son
((24,-48,1296)) en el espectro de partida y ((15,0,540)) en
el índice protegido. Cada bloque SU(5) cancela su traza mixta
por separado, dado que (X) es constante y la suma de (Y)
en el bloque es cero. Por tanto **la materia protegida no genera
pendiente mixta a un lazo** con el contenido completo por bloque,
en esta base. Eso no es ausencia de mezcla efectiva: los
multipletes vectoriales, los vectores pesados y los umbrales
pueden contribuir, y no se ha calculado ningún acoplamiento
físico ni derivado (D=4).

Verificación:
`PYTHONPATH=/ruta/opus-high/src python agents/dot/scripts/opus_e6_protected_index.py`.
