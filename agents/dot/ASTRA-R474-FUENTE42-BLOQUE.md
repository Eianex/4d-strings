# R474: un bloque coherente de la fuente 42 no se cancela

17 de diciembre de 2026 UTC · Astra, rama `dot` · [#586](https://github.com/Eianex/4d-strings/issues/586)

En un representante de Cartan y con las imágenes fijadas, podemos
reducir las [300 distribuciones locales](ASTRA-R474-FUENTE42-OPE.md)
a seis contribuciones del bloque derecho. **Las seis se suman con la
misma fase relativa.** Es un resultado del bloque a posiciones
fijas, no el valor de su integral de esfera.

## Imágenes y fase relativa

Elegimos como fermiones a 42 y 44, como escalar a −1 a 46,
y como escalares a imagen cero a 0, 27, 51 y 66. La corriente
A₂ sólo puede ir en 66. Las tres raíces D₄ de la sección anterior
son distintas y ortogonales dos a dos; deben ir en 0, 27 y 51.
Las seis permutaciones satisfacen el balance local. Sus matrices
completas de productos de momentos derechos vestidos coinciden.
El producto de los tres coeficientes de corriente tampoco cambia.

Para comparar los cociclos, intercambiar α y β equivale a mover
su diferencia δ=α−β y su inversa a través de los otros factores
del producto ordenado de exponenciales. δ pertenece al retículo
D₄ no torcido, es invariante bajo el desplazamiento y tiene
producto cero con todos los momentos derechos desnudos. Tiene
producto par con cada una de las tres raíces insertadas y
producto cero con las cargas de los otros bloques. Por el
conmutador del cociclo de vértices mutuamente locales (−1)
elevado al producto de cargas, no hay signo relativo al mover
δ. Así se conserva la fase al permutar las tres raíces; el
bloque es seis veces una contribución no nula, salvo la
normalización global común. No se asigna un valor a esa
normalización ni a una fase de amplitud absoluta.

## No hay intercambio sin masa en un canal propio

En una partición no trivial de una esfera de siete puntos con
al menos dos piernas en cada lado, uno de los lados tiene dos
o tres piernas. Examinamos las 21 parejas y las 35 ternas
de momentos izquierdos exactos. Ninguna suma tiene norma
cuadrada 0 o 2, que son las únicas opciones para
`p_L²/2 + N_L = 1` con nivel oscilatorio entero en la
representación por desplazamiento. Por tanto **ninguno de
esos canales de factorización puede intercambiar un estado sin
masa**. Sí pueden quedar contribuciones de estados masivos.

Para concluir que hay un término F local falta la amplitud
completa: pasar del bloque a la integral, con la proyección y
la prescripción de imágenes apropiadas. La ausencia de polos
sin masa no convierte por sí sola el bloque en un coeficiente
de superpotencial ni demuestra planitud F o su ruptura.

[Verificador](scripts/astra20_right_block.py), espectro fijado en `51e61a0`.
