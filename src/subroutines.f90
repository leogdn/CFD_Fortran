! création maillage régulier 2d

! Subroutine pour lire les paramètres de simulation depuis un fichier dans la structure de type do_ent
subroutine read_data(data_file,a1)
use m_type
implicit none

character(len=18), intent(in) :: data_file
type(do_ent), intent(inout) ::a1

    open(10,file=data_file)
    read(10,*)
    read(10,*) a1%Kappa
    read(10,*) a1%C0
    read(10,*) a1%C1
    read(10,*) a1%L
    read(10,*) a1%D
    read(10,*) a1%alpha
    read(10,*)
    read(10,*) a1%Nx
    read(10,*) a1%Ny
    read(10,*) a1%CFL
    read(10,*) a1%R
    close(10)

end subroutine

!calcule les coordonnées d'un maillage régulier à deux dimensions et écrit ces coordonnées dans un fichier de résultats
subroutine maillage_deuxd(a1, x2d_reg, y2d_reg)
use m_type
implicit none

type(do_ent), intent(in) ::a1
real, dimension(a1%Nx+1,a1%Ny+1) :: x2d_reg 
real, dimension(a1%Nx+1,a1%Ny+1) :: y2d_reg
integer :: i , j 
! calcul des coordonnees du maillage regulier
  do j=1,a1%Ny+1
    do i=1,a1%Nx+1
      x2d_reg(i,j) = 2 *a1%L * (real(i)-1) / (real(a1%Nx)-1.)
      y2d_reg(i,j) = a1%L * (real(j)-1) / (real(a1%Ny)-1.)
    end do
  end do


! creation du fichier de resultats et ecriture dans ce fichier
  open(20,file='resultats.dat')
  write(20,*) "--- tableau x2d_reg (i=1,a1%Nx sur une ligne) ---"
  do j=1,a1%Ny+1
    write(20,*) (x2d_reg(i,j),i=1,a1%Nx+1)
  end do
  write(20,*) "--- tableau y2d_reg (i=1,a1%Nx sur une ligne) ---"
  do j=1,a1%Ny+1
    write(20,*) (y2d_reg(i,j),i=1,a1%Nx+1)
  end do
  close(20)

end subroutine maillage_deuxd

! Calcul des pas spaciaux dans les directions x et y

subroutine calc_dx_dy(a1, dx, dy)
use m_type
implicit none

type(do_ent), intent(in) ::a1
real, intent(out) :: dx
real, intent(out) :: dy

dx = 2*a1%L/a1%Nx
dy = a1%L/a1%Ny
print*,"dx,dy=",dx,dy

end subroutine calc_dx_dy

! Initialisation de la concentration

subroutine init_conc(a1, x2d_reg, y2d_reg, dx, dy, C)
use m_type
implicit none

type(do_ent), intent(in) ::a1
real, intent(in) :: dx
real, intent(in) :: dy
real, dimension(a1%Nx+1,a1%Ny+1), intent(in) :: x2d_reg, y2d_reg
real, dimension(a1%Nx,a1%Ny), intent(out) :: C
real :: delta
integer :: i,j

!Cas normal (commenter pour la validation)

  delta = (2./3.)*min(2*a1%L/a1%Nx,a1%L/a1%Ny)
  do j=1,a1%Ny
    do i=1,a1%Nx
       C(i,j) = a1%C1 + 0.5*(a1%C0-a1%C1)*(1+erf((sqrt((x2d_reg(i,j)+(0.5*dx)-a1%L)**2 &
       +(y2d_reg(i,j)+(0.5*dy)-0.5*a1%L)**2)-0.5*a1%D)/delta))
     end do
   end do
   
! Validation (décommenter pour la validation)

	!do j=1,a1%Ny
		!do i=1,a1%Nx
			!if (2*j<= a1%Ny) then
				!C(i,j) = a1%C1
			!else
				!C(i,j) = a1%C0
			!end if
		!end do
   !end do


end subroutine init_conc

! Calcul du champ de vitesse

subroutine calc_champ_vit(a1, x2d_reg, y2d_reg, u, v,dx,dy)
use m_type
implicit none

type(do_ent), intent(in) ::a1
real, intent(in) :: dx
real, intent(in) :: dy
real, dimension(a1%Nx+1,a1%Ny+1), intent(in) :: x2d_reg, y2d_reg
real, dimension(a1%Nx+1,a1%Ny), intent(out) :: u
real, dimension(a1%Nx,a1%Ny+1), intent(out) :: v
real :: pi
integer :: i,j

! Cas normal (commenter pour la validation)

  pi = acos(-1.)
  do j=1,a1%Ny
    do i=1,a1%Nx +1
        u(i,j) = a1%alpha*sin(pi*(x2d_reg(i,j)+(0.5*dx))/a1%L)*cos(pi*y2d_reg(i,j)/a1%L)
        !print*, u(i,j)
     end do
   end do
   do i=1,a1%Nx
     do j=1,a1%Ny +1
        v(i,j) = -1.*a1%alpha*cos(pi*x2d_reg(i,j)/a1%L)*sin(pi*(y2d_reg(i,j)+(0.5*dy))/a1%L)
        !print*, v(i,j)
     end do
   end do
   
! Validation (decommenter pour la validation)

	!do j=1,a1%Ny
		!do i=1,a1%Nx +1
			!u(i,j) = 0
		!end do
   	!end do
	!do i=1,a1%Nx
		!do j=1,a1%Ny +1
        	!v(i,j) = a1%alpha
     	!end do
   	!end do
	

	

end subroutine calc_champ_vit

! Calcul du pas temporel d'après la formule de l'énoncé
subroutine pas_temps(a1, dt, u, v, dx, dy)
use m_type
implicit none

type(do_ent), intent(in) ::a1
real, intent(out) :: dt
real, dimension(a1%Nx+1,a1%Ny), intent(in) :: u
real, dimension(a1%Nx,a1%Ny+1), intent(in) :: v
real, intent(in) :: dx
real, intent(in) :: dy
integer :: i ,j 
real :: t_min
real :: t_new
real :: u_moy,v_moy

t_min = 0.

! Recherche sur le domaine du minimum de la formule de l'énoncé
do i=1,a1%Nx
    do j=1,a1%Ny
    	u_moy = 0.5*(u(i,j)+u(i+1,j))
    	v_moy = 0.5*(v(i,j)+v(i,j+1))
        t_new = 1.0/((abs(u_moy)/(a1%CFL*dx))+(abs(v_moy)/(a1%CFL*dy))+(a1%Kappa/a1%R)*(1.0/(dx**2) + 1.0/(dy**2)))
        if ((i==1 .AND. j==1).OR.(t_min > t_new)) then
            t_min = t_new
        end if 
    end do 
end do
dt = t_min
end subroutine pas_temps

! Calcul des flux advectifs
subroutine flux_adv(a1, u, v, C, dx, dy, F_adv_sud ,F_adv_est , F_adv_ouest, F_adv_nord) 
use m_type
implicit none 
type(do_ent), intent(in) ::a1
 real, dimension(a1%Nx+1,a1%Ny), intent(in) :: u
real, dimension(a1%Nx,a1%Ny+1), intent(in) :: v
real, dimension(a1%Nx,a1%Ny), intent(in) :: C
real, intent(in) :: dx
real, intent(in) :: dy
integer:: i , j 
real,dimension(a1%Nx,a1%Ny) ,intent(out)  :: F_adv_sud ,F_adv_est , F_adv_ouest, F_adv_nord    
!condition aux limites des flux adv
	do j=1,a1%Ny
		F_adv_ouest(1,j)=0
	end do 
	
	do j=1,a1%Ny
		F_adv_est(a1%Nx,j)=0
	end do 

	do i=1,a1%Nx
		F_adv_sud(i,1)=0
	end do 

	do i=1,a1%Nx
		F_adv_nord(i,a1%Ny)=0
	end do 
 !! calcul des flux adv ouest 
	do i=2,a1%Nx
	do j=1,a1%Ny
		if (u(i,j)>=0) then
			F_adv_ouest(i,j)=-u(i,j)* C(i-1,j) * dy  
		else 
			F_adv_ouest(i,j)=-u(i,j)* C(i,j) * dy 
		end if 
	end do 
	end do 
 !! calcul des flux adv est 
	do i=1,a1%Nx-1
	do j=1,a1%Ny
		if (u(i+1,j)>=0) then
			F_adv_est(i,j)=u(i+1,j)* C(i,j) * dy 
		else 
			F_adv_est(i,j)=u(i+1,j)* C(i+1,j) * dy 
		end if 
	end do 
	end do 
 !! calcul des flux adv sud
	do i=1,a1%Nx
	do j=2,a1%Ny
		if (v(i,j)>=0) then
			F_adv_sud(i,j)=- v(i,j) * C(i,j-1) * dx
		else 
			F_adv_sud(i,j)=-v(i,j)* C(i,j)* dx 
		end if 
		end do 
	end do 
 !! calcul des flux adv nord 
	do i=1,a1%Nx
	do j=1,a1%Ny-1
		if (v(i,j+1)>=0) then
			F_adv_nord(i,j)=v(i,j+1)*C(i,j)*dx 
		else 
			F_adv_nord(i,j)=v(i,j+1)*C(i,j+1)*dx 
		end if  
	end do 
	end do 
  

end subroutine flux_adv

!Calcul des flux diffusifs
subroutine flux_diff(a1,  C, dx, dy, F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord) 
use m_type
implicit none 
type(do_ent), intent(in) ::a1

real, dimension(a1%Nx,a1%Ny), intent(in) :: C
real, intent(in) :: dx
real, intent(in) :: dy
integer:: i , j 
real,dimension(a1%Nx,a1%Ny) ,intent(out)  :: F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord 
! condition limite flux diff

	do j=1,a1%Ny
		F_diff_ouest(1,j)=0
		
	end do 
	
	do j=1,a1%Ny
		F_diff_est(a1%Nx,j)=0
	end do 

	do i=1,a1%Nx
		F_diff_sud(i,1)=0
	end do 

	do i=1,a1%Nx
		F_diff_nord(i,a1%Ny)=0
	end do 
!! calcul de flux diffusif nord 

 do j=1,a1%Ny-1
    do i=1,a1%Nx
       F_diff_nord(i,j)=(C(i,j+1) - C(i,j)) * a1%Kappa * dx / dy
     end do
   end do
! calcul de flux diffusif sud
do j=2,a1%Ny
    do i=1,a1%Nx
       F_diff_sud(i,j) = -(C(i,j) - C(i,j-1)) * a1%Kappa * dx/dy
     end do
   end do

! calcul de flux diffusif est 
do j=1,a1%Ny
    do i=1,a1%Nx-1
       F_diff_est(i,j)=((C(i+1,j)-C(i,j))/dx)*a1%Kappa*dy
     end do
end do
! calcul de flux diffusif ouest 
do j=1,a1%Ny
    do i=2,a1%Nx
       F_diff_ouest(i,j)=-((C(i,j)-C(i-1,j))/dx )*a1%Kappa*dy
     end do
end do
    
   end subroutine flux_diff
   
! Mise à jour de la concentration à chaque étape de calcul
subroutine calc_conc_final(F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord , &
F_adv_sud ,F_adv_est , F_adv_ouest, F_adv_nord ,a1 ,C , Cf , dt ,dx , dy, difference ) 
use m_type
implicit none 
type(do_ent), intent(in) ::a1
  real, dimension(a1%Nx,a1%Ny), intent(out) :: Cf
  real, dimension(a1%Nx,a1%Ny), intent(inout) :: C
  real, dimension(a1%Nx,a1%Ny), intent(out) :: difference
  real,dimension(a1%Nx,a1%Ny) ,intent(in)  :: F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord 
  real,dimension(a1%Nx,a1%Ny) ,intent(in)  :: F_adv_sud ,F_adv_est , F_adv_ouest, F_adv_nord    
  real, intent(in) :: dx
  real, intent(in) :: dy
  real, intent(in) :: dt
  integer:: i , j , k 
  
	do i=1,a1%Nx
		do j=1,a1%Ny
		    ! Relation issue de la discretisation de l'equation de la chaleur
			Cf(i,j)=C(i,j)+((F_diff_sud(i,j)+F_diff_est(i,j)+ F_diff_ouest(i,j)+F_diff_nord(i,j))  &
			-(F_adv_sud(i,j)+F_adv_est(i,j) + F_adv_ouest(i,j) + F_adv_nord(i,j)))*dt*(1./(dx*dy))
			difference(i,j) = Cf(i,j) - C(i,j)
			C(i,j)=Cf(i,j)
		end do 
	end do 

end subroutine  calc_conc_final


!Afficher un profil de concentration normalisée selon une abscisse ou une ordonnée précise
subroutine ecrire_conc(conc_file,C,a1,k,coord)
use m_type
implicit none
character(len=17), intent(in) :: conc_file ! Fichier où les données sont enregistrées
type(do_ent), intent(in) ::a1
integer, intent(in) :: coord ! Si coord = 1 on fixe l'ordonnée, si coord= 0 on fixe l'abcisse
real, dimension(a1%Nx,a1%Ny), intent(in) :: C
real, dimension(a1%Nx,a1%Ny) :: C_norm
integer:: i , j, k ! k est la coordonnée fixée
    open(11,file=conc_file)
    if (coord == 1) then
        do j=1,a1%Ny
            C_norm(k,j) = (C(k,j)-a1%C0)/(a1%C1-a1%C0)
            write(11,*) C_norm(k,j)
        end do
    else
        do i=1,a1%Nx
            C_norm(i,k) = (C(i,k)-a1%C0)/(a1%C1-a1%C0)
            write(11,*) C_norm(i,k) 
        end do
    end if
    close(11)
    
end subroutine ecrire_conc

! Fonction porte de hauteur 1 entre a et b
subroutine porte(x, a, b, result)
        implicit none
        real, intent(in) :: x, a, b
        real, intent(out) :: result

        ! Calculer la fonction porte
        if (x >= a .and. x <= b) then
            result = 1.0
        else
            result = 0.0
        end if
end subroutine porte

! Ecriture du profil théorique de concentration selon une abcisse  ou une ordonnée fixée
subroutine ecrire_conc_theo(conc_file_theo,a1,k,coord,x2d_reg, y2d_reg,t,type_cas)
use m_type
implicit none
real, intent(in) :: t
type(do_ent), intent(in) ::a1
real, dimension(a1%Nx+1,a1%Ny+1), intent(in) :: x2d_reg, y2d_reg
character(len=22), intent(in) :: conc_file_theo  !Fichier où les données sont enregistrées
integer, intent(in) :: coord ! Si coord = 1 on fixe l'ordonnée, si coord= 0 on fixe l'abcisse
character(len=1), intent(in) :: type_cas ! Si type_cas = 'd' cas diffusif, si type_cas = 'a' cas advectif
real, dimension(a1%Ny) :: C_theoy
real, dimension(a1%Nx) :: C_theox
real :: x, a, b, val_porte
integer:: i , j, k ! k est la coordonnée fixée
    ! Cas diffusif
    if (type_cas == 'd') then    
        open(12,file=conc_file_theo)
        if (coord == 1) then
            do j=1,a1%Ny
                C_theoy(j) = 0.5*(1-erf((y2d_reg(k,j)-0.5*a1%L)/(2*sqrt(a1%Kappa*t))))
                !print*, C_theo(j)
                write(12,*) C_theoy(j)
            end do
        else
            do i=1,a1%Nx
                C_theox(i) = 0.5*(1-erf((x2d_reg(i,k)-a1%L)/(2*sqrt(a1%Kappa*t))))
                write(12,*) C_theox(i)
            end do
        end if
     ! Cas advectif
     else if (type_cas == 'a') then
        open(12,file=conc_file_theo)
        if (coord == 1) then
            do j=1,a1%Ny
                a = a1%alpha*t
                b = a + 0.5*a1%L
                call porte(y2d_reg(k,j),a,b,val_porte)
                C_theoy(j) = val_porte
                !print*, C_theo(j)
                write(12,*) C_theoy(j)
            end do
        else
            do i=1,a1%Nx
                a = a1%alpha*t
                b = a + a1%L
                call porte(x2d_reg(i,k),a,b,val_porte)
                C_theox(i) = val_porte
                write(12,*) C_theox(i)
            end do
        end if
    else
        print*, 'Erreur'
    end if
        
    close(12)
    
end subroutine ecrire_conc_theo

! Calculer la moyenne de C sur tout le domaine
subroutine calculer_moyenne(C,a1, conc_moy_file)
  use m_type
  implicit none
  character(len=12), intent(in) :: conc_moy_file ! Fichier où les données sont enregistrées
  type(do_ent), intent(in) ::a1
  real, dimension(a1%Nx,a1%Ny), intent(in) :: C
  real :: moyenne
  integer :: i, j
  integer :: n, m
  
  n = a1%Nx
  m = a1%Ny
  
  moyenne = 0.0
  do i = 1, n
     do j = 1, m
        moyenne = moyenne + C(i,j)
     end do
  end do
  moyenne = moyenne / real(n * m)
  
  open(13, file=conc_moy_file, status='old', action='write', position='append')
  write(13, *) moyenne
  close(13)
  
end subroutine calculer_moyenne

! Calcul du maximum de C sur tout le domaine
subroutine calculer_max(C, a1, conc_max_file)
  use m_type
  implicit none
  character(len=12), intent(in) :: conc_max_file
  type(do_ent), intent(in) :: a1
  real, dimension(a1%Nx, a1%Ny), intent(in) :: C
  real :: max_value
  integer :: i, j
  integer :: n, m

  n = a1%Nx
  m = a1%Ny
    
  ! Recherche du max
  max_value = C(1, 1)
  do i = 1, n
    do j = 1, m
      if (C(i, j) > max_value) then
        max_value = C(i, j)
      end if
    end do
  end do

  open(13, file=conc_max_file, status='old', action='write', position='append')
  write(13, *) max_value
  close(13)

end subroutine calculer_max

!! Subroutines utilisées dans la tentative de réalisation de l'exploitation utilisant Peclet

! Calcul des valeurs de kappa à partir d'un tableau contenant les Pe
subroutine calculate_diffusivity(Pe_values, a1  , k )
    use m_type
    implicit none
     type(do_ent), intent (  inout ) :: a1
    integer, parameter :: n_pe = 7
real, dimension(n_pe)  :: Pe_values
   
    integer , intent (in ) :: k

   
       a1%kappa = a1%alpha / (Pe_values(k) * a1%L) ! Kappa est modifié
   
    
end subroutine calculate_diffusivity


subroutine simulate_and_save_results(a1,  max_conce, Pe_values)
    use m_type
    implicit none
    type(do_ent), intent(in) :: a1
   
    real, dimension(2199), intent(in) :: max_conce
    real, dimension(:), intent(in) :: Pe_values
 

    integer :: i, t95 , j
    real :: t

    open(unit=99, file='peclet.dat', status='old', action='write', position='append')

    do i = 1, size(Pe_values)
        t95 = -1
        t = 3.66392919e-06  ! Initialisation du temps

        do j = 1, 2999
            if (abs(max_conce(j) - max_conce(j+1)) / max_conce(j) < 0.05 .and. t95 == -1) then
                t95 = t
            end if
        end do

        print*,  'Pe = ', Pe_values(i), ', t95% = ', t95
    end do

    close(99)
end subroutine simulate_and_save_results
