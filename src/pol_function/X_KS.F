! License-Identifier: GPL
!
! Copyright (C) 2013 The Yambo Team
!
! Authors (see AUTHORS file for details): GS
!
!
! Solve St equation with perturbation XPVPSI
!
subroutine X_KS(X,Xw,Xen,WF_G)
 use pars,          ONLY:SP,cI 
 use wave_func,     ONLY:WAVEs
 use matrix,        ONLY:PAR_matrix
 use electrons,     ONLY:levels,n_sp_pol
 use frequency,     ONLY:w_samp
 use R_lattice,     ONLY:qindx_X,bz_samp,G_m_G,bare_qpg
 use D_lattice,     ONLY:DL_vol
 use collision_el,  ONLY:elemental_collision 
 use X_m,           ONLY:X_t,X_cols,X_rows,X_PVPSI,V_pert
 !
#include<dev_defs.h>
#include<y_memory.h>
 !
 ! Work Space
 !
 type(levels)         :: Xen 
 type(X_t)            :: X
 type(bz_samp)        :: Xk
 type(w_samp)         :: Xw
 type(WAVEs)          :: WF_G
 !
 integer      :: ig1,ig2,ig3,iw,il,ib,i_spinor,iv,isc,j
 complex(SP)  :: tmp,val
 complex(SP)  :: H_times_Cg(X%ng)
 real(SP),parameter :: alpha=1.02_SP
 real(SP)     :: psi2(maxval(Xen%nbf)),acc_norm
 !
 !
 ! projector check
 !
 !do ib=1,2
 ! do iv=1,maxval(Xen%nbf)
 !   do ig2=1,8
 !    do i_spinor=1,n_sp_pol
 !     val=(0._SP,0._SP)
 !     acc_norm=0._SP
 !     !DEV_OMP parallel do default(shared) private(ig1) reduction(+:val,acc_norm)
 !     do ig1=X_rows(1),X_rows(2)
 !         val=val+conjg(WF_G%c(ig1,i_spinor,iv))*X_PVPSI(ig1,ig2,1,i_spinor,ib)
 !         acc_norm=acc_norm+abs(WF_G%c(ig1,i_spinor,iv))**2
 !     end do
 !     !   
 !     psi2(iv) = acc_norm
 !     write(65,*) ib,iv,i_spinor,ig2,abs(val)
 !     write(66,*) ib,iv,i_spinor,ig2,abs(val)/sqrt(sum(abs(X_PVPSI(:,ig2,1,i_spinor,ib))**2,dim=1))
 !    end do
 !   end do
 !   if (ib==1) then
 !    write(67,*) iv,sqrt(psi2(iv))      
 !    write(68,*) iv,sqrt(sum(abs(WF_G%c(:,1,iv))**2,dim=1)) 
 !    if (iv>ib) write(67,*) iv,ib,abs(sum(conjg(WF_G%c(:,1,ib)*WF_G%c(:,1,iv)),dim=1))
 !   end if
 ! end do
 !end do
 !stop 'testing'
 !
 ! Loop to solve St.
 ! We have to solve twice for each frequency, as both \Deltac^(+)+ and \Deltac^(-) are needed to determine the density
 ! (H-E_m\pm w) \Deltac^(\pm) = X_PVPSI(G,G',w,is,ib)
 !
 do ib=X%ib(1),X%ib(2)
  do i_spinor=1,n_sp_pol
   do iw=1,Xw%n_freqs
    do ig2=X_cols(1),X_cols(2)
      !
      do j=0,1
      !
      ! ansatz, built through the projector as
      ! 
      ! \Deltac_{G,G',w,is,ib}=X_PVPSI(G,G',w,is,ib)/(|G|^2/2-E_m \pm w +\alpha)
      !
      do ig1=X_rows(1),X_rows(2)
         c(ig1)=X_PVPSI(ig1,ig2,iw,i_spinor,ib)/(bare_qpg(1,ig1)**2/ &
&                2._SP-Xen%E(ib,1,i_spinor)+(2*j-1)*(Xw%er(iw)+cI*Xw%dr(iw))+alpha)
      end do
      !
      ! Calculate convolution of KS 
      !
      d(ig2)= H_times_Cg(c,Xen,Xk,X) 
      !
      end do
    end do
   end do 
  end do
 end do 
 !
 !
#ifdef _GPU
 YAMBO_FREE_GPU(DEV_VAR(Hzero_G))
#endif
 !
end subroutine
 !
 ! calculate convolution of KS hamiltonian*vec(G)
 !
function H_times_Cg(C_g,Xen,Xk,X)
 use pars,           ONLY:SP
 use fft_m,          ONLY:fft_size,fft_dim,fft_g_table,fftw_plan
 use electrons,      ONLY:n_sp_pol,n_spinor,levels
 use frequency,      ONLY:w_samp
 use R_lattice,      ONLY:qindx_X,bz_samp,G_m_G,bare_qpg
 use D_lattice,      ONLY:DL_vol,n_atomic_species,n_atoms_species
 use X_m,            ONLY:X_t
 use QP_m,           ONLY:QP_ng_SH
 use wave_func,      ONLY:wf_ng,wf_igk,wf_ncx,wf_nc_k
 use global_XC,      ONLY:WF_kind 
 use xc_functionals, ONLY:V_xc
 use pseudo,         ONLY:pp_kbv_dim_yambo
 !
#include<dev_defs.h>
#include<y_memory.h>
 !
 type(levels) :: Xen
 type(X_t)    :: X 
 type(bz_samp):: Xk
 !
 ! Work Space
 !
 complex(SP)  :: H_times_Cg(X%ng)
 integer      :: j,ig1,ig2,i_spinor,i_sp_pol,nc
 complex(SP)  :: C_g(X%ng),C_c(wf_ncx),vhr(fft_size,n_sp_pol),V_loc(fft_size,n_sp_pol)
 complex(SP), allocatable :: aux(:)
 complex(SP)              :: K_nl(wf_ncx,pp_kbv_dim_yambo,n_sp_pol)
 real(SP)                 :: s_nl(pp_kbv_dim_yambo,n_sp_pol),proj(pp_kbv_dim_yambo,wf_ncx)  
 real(SP)                 :: V_nl_c(wf_ncx)
 !
 ! do the convolution with the local part of KS hamiltonian
 !
 ! v in real space
 YAMBO_ALLOC(aux,(fft_size))
  aux = (0._SP,0._SP)
 do ig1=1,X%ng
   aux(fft_g_table(ig1,1)) = C_g(ig1)            
 enddo
 !
#if defined _FFTW
 call dfftw_destroy_plan(fftw_plan); fftw_plan=0
 call fft_3d(aux,fft_dim,+1,fftw_plan)       
#else
 call fft_3d(aux,fft_dim,+1)
#endif
 !
 ! product in real space
 aux = aux*(vhr(:,1)+V_xc(:,1)+V_loc(:,1))                 
 !
 ! transform back in reciprocal space
 !
#if defined _FFTW
 call dfftw_destroy_plan(fftw_plan); fftw_plan=0
 call fft_3d(aux,fft_dim,-1,fftw_plan)
#else
 call fft_3d(aux,fft_dim,-1)
#endif
 !
 ! convolution
 !
 do ig1=1,X%ng
   H_times_Cg(ig1) = cmplx(aux(fft_g_table(ig1,1))/fft_size,kind=SP) 
 enddo
 !
 ! add non local part of the pseudo
 ! this in general is mapped on the k+G space
 !
 C_c = (0._SP,0._SP)
 nc=wf_nc_k(1)
 do j=1,nc
   ig1=wf_igk(j,1)
   if (ig1<=X%ng) C_c(j)=C_g(ig1)
 enddo
 !
 proj = s_nl*matmul(conjg(transpose(K_nl(1:nc,:))),C_c)
 V_nl_c=matmul(K_nl(1:nc,:), proj) 
 !
 do j=1,nc
   ig1=wf_igk(j,1)
   if (ig1<=X%ng) H_times_Cg(ig1)=H_times_Cg(ig1)+V_nl_c(j)            ! back to g_vec order
 enddo
 !
 end function

 !
 ! set up KS Hamiltonian in fft space
 !
subroutine KS_ham(Xen,Xk,X)
 use pars,           ONLY:SP,cZERO
 use fft_m,          ONLY:fft_size,fft_dim,fft_g_table,fftw_plan
 use electrons,      ONLY:n_sp_pol,n_spinor,levels
 use frequency,      ONLY:w_samp
 use R_lattice,      ONLY:qindx_X,bz_samp,G_m_G,bare_qpg
 use D_lattice,      ONLY:DL_vol,n_atomic_species,n_atoms_species
 use X_m,            ONLY:X_t
 use QP_m,           ONLY:QP_ng_SH
 use wave_func,      ONLY:wf_ng,wf_igk,wf_ncx
 use interfaces,     ONLY:el_density_and_current
 use IO_int,         ONLY:io_control
 use IO_m,           ONLY:VERIFY,REP,OP_RD_CL 
 use xc_functionals, ONLY:V_xc,XC_potential_driver
 use global_XC,      ONLY:WF_xc_functional,WF_kind 
 use pseudo,         ONLY:pp_kbs,pp_table,pp_kbv_table,pp_n_l_times_proj_max, &
&                         pp_kbv_dim_yambo,pp_kbv_dim_atom
 !
#include<dev_defs.h>
#include<y_memory.h>
 !
 type(levels) :: Xen
 type(X_t)    :: X 
 type(bz_samp):: Xk
 !
 ! Work Space
 !
 integer      :: ig1,ig2,i_spinor,i_sp_pol,ik
 real(SP)     :: C_g(X%ng)
 real(SP), allocatable    :: rho(:),vhr(:,:),V_loc(:,:),kbv(:,:,:,:)
 complex(SP)              :: K_nl(wf_ncx,pp_kbv_dim_yambo,n_sp_pol)
 real(SP)                 :: s_nl(pp_kbv_dim_yambo,n_sp_pol)  
 real(SP)                 :: V_nl_c(wf_ncx)
 ! check dipoles
 integer                  :: is,ia,ip,npp,npp_tab
 integer                  :: ID,il,im,i_pp,i1_tab,i1,npp_tab_atom
 integer                  :: io_KB_abinit_err,io_KB_pwscf_err,D(3)
 integer, external        :: io_KB_abinit,io_KB_pwscf
 !
 io_KB_abinit_err=-1
 io_KB_pwscf_err =-1
 !
 ! Check for the KB pwscf DB 
 if(.not.io_KB_abinit_err==0) then
   call io_control(ACTION=OP_RD_CL,COM=REP,SEC=(/1/),MODE=VERIFY,ID=ID)
   io_KB_pwscf_err=io_KB_pwscf(ID)
 endif
 !
 ! Check for the KB abinit DB 
 if(.not.io_KB_pwscf_err==0) then
   call io_control(ACTION=OP_RD_CL,COM=REP,SEC=(/1/),MODE=VERIFY,ID=ID)
   io_KB_abinit_err=io_KB_abinit(ID)
 endif
 !
 !  allocate all quantities on the fft grid 
 !
 YAMBO_ALLOC(rho,(fft_size))
 !
 ! hartree
 !
 YAMBO_ALLOC(vhr,(fft_size,n_sp_pol))
 call el_density_and_current(Xen,Xk,rho=rho)
 QP_ng_SH=maxval(G_m_G)
 call V_Hartree(rho,vhr)                     
 !
 ! xc
 !
 YAMBO_ALLOC(V_xc,(fft_size,n_sp_pol))
 V_xc=0._SP
 call XC_potential_driver(Xen,Xk,WF_kind,WF_xc_functional,1)
 !
 ! local part of the pseudo
 !
 YAMBO_ALLOC(V_loc,(fft_size,n_sp_pol)) 

 !
 ! non-local part of the pseudo
 ! dipoles used to build it
 !
 YAMBO_ALLOC(kbv,(wf_ncx,n_spinor,4,pp_kbv_dim_atom))
 K_nl=cZERO
 s_nl=0
 !
 ! evaluate just at Gamma
 ik=1
 !
 do i_sp_pol=1,n_sp_pol
  npp=0
  npp_tab=0
  !
  ip=0
  !
  do is = 1,n_atomic_species
    do ia = 1,n_atoms_species(is)
       !
       npp_tab_atom=npp_tab
       if (io_KB_abinit_err==0) call DIPOLE_kb_abinit_comp(npp,npp_tab,ia,is,ik,i_sp_pol,Xk,kbv)
       if (io_KB_pwscf_err ==0) call DIPOLE_kb_pwscf_comp(npp,npp_tab,ia,is,ik,Xk,kbv)
       if (npp==0) cycle
       !
       ! store projectors and signs in a single array
       K_nl(:,ip+1:ip+npp,n_sp_pol) = kbv(:,1,1,1:npp)  
       !
       i1=0
       i1_tab=npp_tab_atom
       do i_pp=1,pp_n_l_times_proj_max
         il=pp_table(1,is,i_pp)
         if (il==0) cycle
         if (io_KB_abinit_err==0) then
           if (pp_table(3,is,i_pp)/=1) cycle
         endif
         do im=1,2*(il-1)+1
           i1_tab=i1_tab+1
           if (pp_kbv_table(i1_tab)==0) cycle
           i1=i1+1
           s_nl(ip+i1,i_sp_pol)=nint(pp_kbs(is,i_pp))
         enddo
       enddo
       !
       !padding
       ip=ip+npp
       !
    end do   
  end do 
 end do
 !
 YAMBO_FREE(kbv)
 YAMBO_FREE(rho)
 !

 end subroutine
