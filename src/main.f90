program main
use m_type
implicit none

type(do_ent)::a1

! Déclaration des variables
real, dimension(:,:),allocatable :: x2d_reg
real, dimension(:,:),allocatable :: y2d_reg
real :: dx
real:: dy
real, dimension(:,:),allocatable:: C , Cf, F_adv_sud ,F_adv_est , F_adv_ouest, F_adv_nord , &
F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord, difference
real, dimension(:,:),allocatable :: u
real, dimension(:,:),allocatable :: v
real:: dt
integer:: k 

! Lectures des données d'entrée 
call read_data('donnees_entree.dat',a1)

! Défintion des dimensions des variables
allocate(x2d_reg(a1%Nx+1,a1%Ny+1))
allocate(y2d_reg(a1%Nx+1,a1%Ny+1))
allocate(C(a1%Nx,a1%Ny))
allocate(Cf(a1%Nx,a1%Ny))
allocate(difference(a1%Nx,a1%Ny))
allocate(u(a1%Nx+1,a1%Ny))
allocate(v(a1%Nx,a1%Ny+1))
allocate(F_adv_sud(a1%Nx,a1%Ny))
allocate(F_adv_est(a1%Nx,a1%Ny))
allocate(F_adv_ouest(a1%Nx,a1%Ny))
allocate(F_adv_nord(a1%Nx,a1%Ny))
allocate(F_diff_sud(a1%Nx,a1%Ny))
allocate(F_diff_est(a1%Nx,a1%Ny))
allocate(F_diff_ouest(a1%Nx,a1%Ny))
allocate(F_diff_nord(a1%Nx,a1%Ny))

! Défintion du maillage et des pas spaciaux
call maillage_deuxd(a1, x2d_reg, y2d_reg)
call calc_dx_dy(a1, dx, dy)
! Initialisation des vitesses et de la concentration
call init_conc(a1, x2d_reg, y2d_reg, dx, dy, C)
call calc_champ_vit(a1, x2d_reg, y2d_reg, u, v, dx, dy)
! Calcul et affichage du pas de temps
call pas_temps(a1, dt, u, v, dx, dy)
print*, 'dt=',dt
! Création du fichier .vts pour l'état initial
call VTSWriter(0.,0,a1%Nx,a1%Ny,x2d_reg,y2d_reg,C,u,v,'ini')

! Boucle principale de la simulation
! Ici le nombre total d'étapes est 3000, ce nombre peut être modifié si besoin
do k=1,2999
    ! Calcul des flux
	call flux_adv(a1, u, v, C, dx, dy, F_adv_sud ,F_adv_est , F_adv_ouest, F_adv_nord) 
	call  flux_diff(a1,  C, dx, dy, F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord)
	! MaJ de la concentration 
	call calc_conc_final(F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord ,F_adv_sud , &
	F_adv_est , F_adv_ouest, F_adv_nord ,a1 ,C , Cf , dt ,dx , dy, difference )
	! Enregistrement de la concentration à cette étape dans u fichier .vts
 	call VTSWriter(k*dt,k,a1%Nx,a1%Ny,x2d_reg,y2d_reg,C,u,v,'int')
 	! Enregistrement des concentrations moyenne et maximales à cette étape dans un fichier .dat
 	call calculer_moyenne(C,a1, 'conc_moy.dat')
	call calculer_max(C, a1, 'conc_max.dat')
	! Enregistrement des profils de concentration uniquement à une certaine étape, ici k=20, ce nombre peut être modifié si besoin
	! Utilisé pour la validation
 	if (k == 20) then
 	    ! Concentration simulée
 	    call ecrire_conc('concentration.dat',C,a1,50,1)
 	    ! Concentration théorique
 	    call ecrire_conc_theo('concentration_theo.dat',a1,50,1,x2d_reg, y2d_reg,k*dt,'a')
 	end if


end do 

! Enregistrement de la concentration à l'étape finale dans u fichier .vts
k=3000
call VTSWriter(k*dt,k,a1%Nx,a1%Ny,x2d_reg,y2d_reg,C,u,v,'end')

! Désallocation des varialbes
deallocate(x2d_reg)
deallocate(y2d_reg)
deallocate(C)
deallocate(Cf)
deallocate(u)
deallocate(v)
deallocate(F_adv_sud)
deallocate(F_adv_est)
deallocate(F_adv_ouest)
deallocate(F_adv_nord)
deallocate(F_diff_sud)
deallocate(F_diff_est)
deallocate(F_diff_ouest)
deallocate(F_diff_nord)
  
end program main

!! Tentative de modification de main pour effectuer l'exploitation utilisant les nombres de Peclet

! program main
! use m_type
! implicit none

! type(do_ent)::a1

! real, dimension(:,:),allocatable :: x2d_reg
! real, dimension(:,:),allocatable :: y2d_reg
! real :: dx
! real:: dy
! real, dimension(:,:),allocatable:: C , Cf, F_adv_sud ,F_adv_est , F_adv_ouest, F_adv_nord , &
! F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord, difference
! real, dimension(:,:),allocatable :: u
! real, dimension(:,:),allocatable :: v
! real , dimension (:) , allocatable :: c_max
! real:: dt
! integer:: k  , i
! integer ::n_pe=7  
! real, dimension(:), allocatable :: Pe_values

! Pe_values = [1.0e-2, 1.0e-1, 1.0, 10.0, 1.0e2, 1.0e3, 1.0e6]

! call read_data('donnees_entree.dat',a1)

! allocate(x2d_reg(a1%Nx+1,a1%Ny+1))
! allocate(y2d_reg(a1%Nx+1,a1%Ny+1))
! allocate(C(a1%Nx,a1%Ny))
! allocate(Cf(a1%Nx,a1%Ny))
! allocate(difference(a1%Nx,a1%Ny))
! allocate(u(a1%Nx+1,a1%Ny))
! allocate(v(a1%Nx,a1%Ny+1))
! allocate(F_adv_sud(a1%Nx,a1%Ny))
! allocate(F_adv_est(a1%Nx,a1%Ny))
! allocate(F_adv_ouest(a1%Nx,a1%Ny))
! allocate(F_adv_nord(a1%Nx,a1%Ny))
! allocate(F_diff_sud(a1%Nx,a1%Ny))
! allocate(F_diff_est(a1%Nx,a1%Ny))
! allocate(F_diff_ouest(a1%Nx,a1%Ny))
! allocate(F_diff_nord(a1%Nx,a1%Ny))
! allocate(c_max(2999))

! call maillage_deuxd(a1, x2d_reg, y2d_reg)
! call calc_dx_dy(a1, dx, dy)
! call init_conc(a1, x2d_reg, y2d_reg, dx, dy, C)
! call calc_champ_vit(a1, x2d_reg, y2d_reg, u, v, dx, dy)

! call pas_temps(a1, dt, u, v, dx, dy)
! print*, dt
! call VTSWriter(0.,0,a1%Nx,a1%Ny,x2d_reg,y2d_reg,C,u,v,'ini')

! do i=1, n_pe
    ! call calculate_diffusivity(Pe_values, a1 , i)
    ! do k=1,2999
    !     call flux_adv(a1, u, v, C, dx, dy, F_adv_sud ,F_adv_est , F_adv_ouest, F_adv_nord)
    !     call flux_diff(a1, C, dx, dy, F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord)
    !     call calc_conc_final(F_diff_sud ,F_diff_est , F_diff_ouest, F_diff_nord ,F_adv_sud , &
    !     F_adv_est , F_adv_ouest, F_adv_nord ,a1 ,C , Cf , dt ,dx , dy, difference)
    !     call calculer_moyenne(C,a1, 'conc_moy.dat')
    !     call calculer_max(C, a1, 'conc_max.dat')
    !      call VTSWriter(k*dt,k,a1%Nx,a1%Ny,x2d_reg,y2d_reg,C,u,v,'int')
    !      c_max(k)=maxval(C)
        
    !      if (k == 661) then
    !          call ecrire_conc('concentration.dat',C,a1,50,1)
    !          call ecrire_conc_theo('concentration_theo.dat',a1,50,1,x2d_reg, y2d_reg,k*dt)
            
    !      end if

    ! end do
    ! call simulate_and_save_results(a1,  c_max, Pe_values)
! end do
 
! k=3000
! call VTSWriter(k*dt,k,a1%Nx,a1%Ny,x2d_reg,y2d_reg,C,u,v,'end')

! deallocate(x2d_reg)
! deallocate(y2d_reg)
! deallocate(C)
! deallocate(Cf)
! deallocate(u)
! deallocate(v)
! deallocate(F_adv_sud)
! deallocate(F_adv_est)
! deallocate(F_adv_ouest)
! deallocate(F_adv_nord)
! deallocate(F_diff_sud)
! deallocate(F_diff_est)
! deallocate(F_diff_ouest)
! deallocate(F_diff_nord)
! deallocate(C_max)

! end program main

