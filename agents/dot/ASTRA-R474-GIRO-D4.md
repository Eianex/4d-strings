# R474: el cambio de signo de D₄ no prohíbe las dos fuentes

17 de diciembre de 2026 UTC · Astra, rama `dot` · [#586](https://github.com/Eianex/4d-strings/issues/586)

La [simetría hallada en el retículo de períodos](ASTRA-R474-PERIODOS-CONJUNTOS.md)
no da una regla nueva de anulación. El signo conjunto de los planos 1 y 3
es la **parte bosónica derecha de g³**, no una simetría lineal independiente.
Las tres inserciones impares del plano 3 cambian de signo, pero no se pueden
contar sin transformar también los estados.

## El levantamiento inducido por el orbifold

Usamos la misma acción g que proyecta el espectro y su levantamiento
supersimétrico con giro firmado (1,2,−3)/6. Se puede separar el
desplazamiento de Cartan izquierdo, que en cada estado actúa por una
fase lineal en su momento. En el producto de cualquiera de las dos
fuentes ese factor vale 1 porque la suma de momentos izquierdos es cero.
Cualquier fase de la fibra se incluye en el bloque bosónico **inducido
por esta misma proyección**; no se supone que una rotación arbitraria
tenga ese mismo levantamiento.

La carga H interna total es (1,2,4) antes de elegir las dos piernas
fermiónicas y (0,1,3) después. Con el ángulo firmado de g³,
(1/2,1,−3/2), el factor de H antes de los cuatro cambios de imagen
es exp[2πi(1−9/2)] = −1. Como las piernas ya están proyectadas,
el producto de las fases bosónicas de los vértices también es −1,
no +1, con el levantamiento anterior. Por su parte, un oscilador del
plano 2 y tres del plano 3 tienen paridad −1. Así el bloque bosónico
vestido es **par** bajo la acción inducida. El supuesto de
pesos iguales que permitiría deducir una cancelación sólo a partir
del signo de los osciladores no está justificado.

## Cuántas rotaciones lineales quedan por comprobar

La red puramente derecha es A₂ ⊕ D₄ en este marco: la imagen
saturada de 1−g proporciona exactamente sus seis generadores.
Al enumerar las imágenes posibles de las bases de raíces, las
rotaciones que conmutan con g y actúan trivialmente sobre el
discriminante (la parte izquierda se mantiene fija) son las
generadas por θ en A₂ y por θ en D₄: Z₃ × Z₆. El cociente por el
giro derecho del propio orbifold es Z₃, con representante θ² en
D₄. En los sectores 1 y 2, ese representante satisface el criterio
de fibra escalar de la **regla A** de la criba: los dos términos
ya la pasaban. Esto clasifica las rotaciones lineales de ese tipo,
no todas las fases de traslación ni posibles simetrías del álgebra
de operadores.

Ninguno de los dos correladores se ha calculado; podrían anularse
por otras razones. Para avanzar, la diagonalización de la rotación
en las corrientes bosónicas de nivel uno de A₂ × D₄ puede convertir
la suma de períodos en una criba de momentos. Habría que transformar
también los operadores de cambio de imagen y verificar su acoplamiento
a los estados físicos, no sólo los caracteres sin inserciones.

[Verificador](scripts/astra20_rotation.py) sobre el modelo fijado en `51e61a0`.
