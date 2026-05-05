module m_type 
implicit none 

! Type personnalisé utilisé pour stocker les données d'entrée de la simulation
type do_ent

integer :: Nx, Ny ! Nombre de cellules
real :: Kappa, C1, C0, L, D, alpha, CFL, R ! Données physique et de la simulation
 
end type do_ent
 
end module m_type 
