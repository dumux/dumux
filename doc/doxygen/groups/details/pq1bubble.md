@addtogroup PQ1BubbleDiscretization

An extension of the box method is obtained when enriching the trial space by a bubble function.
While the box method is a control-volume finite element scheme with piecewise constant basis functions,
the bubble scheme uses basis functions enriched by a bubble function. The scheme is introduced in @cite Schneider2024.

![Control volume partitioning for the box with bubble method (PQ1Bubble).](pq1bubble.svg){html: width=50%}

The additional degree of freedom at the element center is used to ensure stability, for example in the case
of velocity spaces for the Stokes problem. An additional overlapping control volume is introduced for
the element degree of freedom.

The faces of the overlapping control volume only enter the balance of the element degree of freedom.
`Dumux::overlappingScvfUpwindValue` reconstructs the value transported over such a face from the upwind side
such that it is exact for fields that are linear in space. The Navier-Stokes momentum model uses it for the
advective momentum flux. The CVFE upwind scheme of the porous-medium models limits it to the range of the dof
values of the element (`Dumux::boundedOverlappingScvfUpwindValue`), so that bounded upwind terms like mobilities
stay bounded.
