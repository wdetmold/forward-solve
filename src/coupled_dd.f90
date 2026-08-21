module luscherology_dd_module
  use iso_c_binding
  use ddmodule
  use zeta_dd_module
  implicit none
  private
  public :: luscherology_configure_dd_c
  public :: luscherology_refine_dd_c
  public :: luscherology_determinant_dd_c
  public :: luscherology_full_matrix_dd_c

  integer, parameter :: max_l=6
  integer, parameter :: max_J=6,max_spin=6
  integer, parameter :: max_channels=12,max_couplings=24
  integer, parameter :: max_coefficients=8
  integer, parameter :: max_full_dimension=96
  integer, parameter :: max_blocks=24

  logical, save :: configured=.false.
  integer, save :: cfg_dx=0,cfg_dy=0,cfg_dz=0
  integer, save :: cfg_number_of_channels=0,cfg_number_of_couplings=0
  integer, save :: cfg_number_of_blocks=0
  integer, save :: cfg_full_dimension=0,cfg_lmax=0
  integer, save :: cfg_channel_J(max_channels)=0
  integer, save :: cfg_channel_S(max_channels)=0
  integer, save :: cfg_channel_l(max_channels)=0
  integer, save :: cfg_diagonal_counts(max_channels)=0
  integer, save :: cfg_coupling_first(max_couplings)=0
  integer, save :: cfg_coupling_second(max_couplings)=0
  integer, save :: cfg_coupling_counts(max_couplings)=0
  integer, save :: cfg_block_dimensions(max_blocks)=0
  integer, save :: cfg_basis_channel(max_full_dimension)=0
  integer, save :: cfg_basis_J(max_full_dimension)=0
  integer, save :: cfg_basis_S(max_full_dimension)=0
  integer, save :: cfg_basis_l(max_full_dimension)=0
  integer, save :: cfg_basis_mJ(max_full_dimension)=0
  type(dd_real), save :: cfg_L,cfg_m1_gev,cfg_m2_gev,cfg_hbarc
  type(dd_real), save :: cfg_diagonal_coefficients( &
      max_coefficients,max_channels)
  type(dd_real), save :: cfg_coupling_coefficients( &
      max_coefficients,max_couplings)
  type(dd_complex), save :: cfg_block_basis( &
      max_full_dimension,max_full_dimension,max_blocks)

contains

  function complex_dd(real_part,imaginary_part) result(value)
    type(dd_real), intent(in) :: real_part,imaginary_part
    type(dd_complex) :: value

    value%ddc(1:2)=real_part%ddr
    value%ddc(3:4)=imaginary_part%ddr
  end function complex_dd

  function zero_complex_dd() result(value)
    type(dd_complex) :: value

    value%ddc=0.d0
  end function zero_complex_dd

  function factorial_dd(n) result(value)
    integer, intent(in) :: n
    type(dd_real) :: value
    integer :: k

    if (n<0) then
      value=0.d0
      return
    end if
    value=1.d0
    do k=2,n
      value=value*real(k,c_double)
    end do
  end function factorial_dd

  function parity_dd(n) result(value)
    integer, intent(in) :: n
    type(dd_real) :: value

    if (mod(abs(n),2)==0) then
      value=1.d0
    else
      value=-1.d0
    end if
  end function parity_dd

  function wigner_3j_dd(j1,j2,j3,m1,m2,m3) result(value)
    integer, intent(in) :: j1,j2,j3,m1,m2,m3
    type(dd_real) :: value,triangle,norm,sum,denominator
    integer :: z,zmin,zmax

    if (m1+m2+m3/=0 .or. abs(m1)>j1 .or. abs(m2)>j2 .or. &
        abs(m3)>j3 .or. j3<abs(j1-j2) .or. j3>j1+j2) then
      value=0.d0
      return
    end if
    triangle=factorial_dd(j1+j2-j3)*factorial_dd(j1-j2+j3)* &
             factorial_dd(-j1+j2+j3)/factorial_dd(j1+j2+j3+1)
    norm=sqrt(triangle*factorial_dd(j1+m1)*factorial_dd(j1-m1)* &
              factorial_dd(j2+m2)*factorial_dd(j2-m2)* &
              factorial_dd(j3+m3)*factorial_dd(j3-m3))
    zmin=max(0,max(j2-j3-m1,j1-j3+m2))
    zmax=min(j1+j2-j3,min(j1-m1,j2+m2))
    sum=0.d0
    do z=zmin,zmax
      denominator=factorial_dd(z)*factorial_dd(j1+j2-j3-z)* &
                  factorial_dd(j1-m1-z)*factorial_dd(j2+m2-z)* &
                  factorial_dd(j3-j2+m1+z)*factorial_dd(j3-j1-m2+z)
      sum=sum+parity_dd(z)/denominator
    end do
    value=parity_dd(j1-j2-m3)*norm*sum
  end function wigner_3j_dd

  function clebsch_gordan_dd(j1,m1,j2,m2,J,M) result(value)
    integer, intent(in) :: j1,m1,j2,m2,J,M
    type(dd_real) :: value

    if (m1+m2/=M) then
      value=0.d0
      return
    end if
    value=parity_dd(j1-j2+M)*sqrt(real(2*J+1,c_double))* &
          wigner_3j_dd(j1,j2,J,m1,m2,-M)
  end function clebsch_gordan_dd

  function complex_integer_power_dd(value,n) result(power)
    type(dd_complex), intent(in) :: value
    integer, intent(in) :: n
    type(dd_complex) :: power
    type(dd_real) :: one,zero
    integer :: k

    one=1.d0
    zero=0.d0
    power=complex_dd(one,zero)
    do k=1,n
      power=power*value
    end do
  end function complex_integer_power_dd

  subroutine orthonormalize_block_dd(block,status)
    integer, intent(in) :: block
    integer, intent(out) :: status
    type(dd_complex) :: candidate(max_full_dimension),overlap
    type(dd_real) :: norm2,inverse_norm,tolerance
    integer :: col,prior,row

    status=0
    tolerance='1e-24'
    do col=1,cfg_block_dimensions(block)
      candidate=zero_complex_dd()
      do row=1,cfg_full_dimension
        candidate(row)=cfg_block_basis(row,col,block)
      end do
      do prior=1,col-1
        overlap=zero_complex_dd()
        do row=1,cfg_full_dimension
          overlap=overlap+conjg(cfg_block_basis(row,prior,block))* &
                  candidate(row)
        end do
        do row=1,cfg_full_dimension
          candidate(row)=candidate(row)-overlap* &
                         cfg_block_basis(row,prior,block)
        end do
      end do
      norm2=0.d0
      do row=1,cfg_full_dimension
        norm2=norm2+ddreal(conjg(candidate(row))*candidate(row))
      end do
      if (norm2<tolerance) then
        status=7
        return
      end if
      inverse_norm=1.d0/sqrt(norm2)
      do row=1,cfg_full_dimension
        cfg_block_basis(row,col,block)=inverse_norm*candidate(row)
      end do
    end do
  end subroutine orthonormalize_block_dd

  subroutine luscherology_configure_dd_c( &
      status,dx,dy,dz,L_components,m1_components,m2_components, &
      hbarc_components,number_of_channels,channel_J,channel_S,channel_l, &
      diagonal_counts,diagonal_components,number_of_couplings, &
      coupling_first,coupling_second,coupling_counts, &
      coupling_components,number_of_blocks,block_dimensions, &
      block_basis_components) bind(C)
    integer(c_int), intent(out) :: status
    integer(c_int), value, intent(in) :: dx,dy,dz
    integer(c_int), value, intent(in) :: number_of_channels
    integer(c_int), value, intent(in) :: number_of_couplings,number_of_blocks
    real(c_double), intent(in) :: L_components(2),m1_components(2)
    real(c_double), intent(in) :: m2_components(2),hbarc_components(2)
    integer(c_int), intent(in) :: channel_J(*),channel_S(*),channel_l(*)
    integer(c_int), intent(in) :: diagonal_counts(*)
    real(c_double), intent(in) :: diagonal_components(*)
    integer(c_int), intent(in) :: coupling_first(*),coupling_second(*)
    integer(c_int), intent(in) :: coupling_counts(*)
    real(c_double), intent(in) :: coupling_components(*)
    integer(c_int), intent(in) :: block_dimensions(*)
    real(c_double), intent(in) :: block_basis_components(*)
    integer :: channel,coupling,coefficient,block,col,row,component_offset
    integer :: basis_index,mJ

    configured=.false.
    status=0
    if (number_of_channels<1 .or. number_of_channels>max_channels .or. &
        number_of_couplings<0 .or. number_of_couplings>max_couplings .or. &
        number_of_blocks<1 .or. number_of_blocks>max_blocks) then
      status=1
      return
    end if
    cfg_dx=dx
    cfg_dy=dy
    cfg_dz=dz
    cfg_L%ddr=L_components
    cfg_m1_gev%ddr=m1_components
    cfg_m2_gev%ddr=m2_components
    cfg_hbarc%ddr=hbarc_components
    if (cfg_L<=0.d0 .or. cfg_m1_gev<=0.d0 .or. &
        cfg_m2_gev<=0.d0 .or. cfg_hbarc<=0.d0) then
      status=3
      return
    end if

    cfg_number_of_channels=number_of_channels
    cfg_number_of_couplings=number_of_couplings
    cfg_number_of_blocks=number_of_blocks
    cfg_full_dimension=0
    cfg_lmax=0
    do channel=1,max_channels
      do coefficient=1,max_coefficients
        cfg_diagonal_coefficients(coefficient,channel)=0.d0
      end do
    end do
    do coupling=1,max_couplings
      do coefficient=1,max_coefficients
        cfg_coupling_coefficients(coefficient,coupling)=0.d0
      end do
    end do
    do channel=1,cfg_number_of_channels
      cfg_channel_J(channel)=channel_J(channel)
      cfg_channel_S(channel)=channel_S(channel)
      cfg_channel_l(channel)=channel_l(channel)
      cfg_diagonal_counts(channel)=diagonal_counts(channel)
      if (cfg_channel_J(channel)<0 .or. cfg_channel_J(channel)>max_J .or. &
          cfg_channel_S(channel)<0 .or. &
          cfg_channel_S(channel)>max_spin .or. &
          cfg_channel_l(channel)<0 .or. cfg_channel_l(channel)>max_l .or. &
          cfg_channel_J(channel)<abs(cfg_channel_l(channel)- &
                                     cfg_channel_S(channel)) .or. &
          cfg_channel_J(channel)>cfg_channel_l(channel)+ &
                                 cfg_channel_S(channel) .or. &
          cfg_diagonal_counts(channel)<1 .or. &
          cfg_diagonal_counts(channel)>max_coefficients) then
        status=4
        return
      end if
      cfg_full_dimension=cfg_full_dimension+2*cfg_channel_J(channel)+1
      cfg_lmax=max(cfg_lmax,cfg_channel_l(channel))
      do coefficient=1,cfg_diagonal_counts(channel)
        component_offset=2*((channel-1)*max_coefficients+coefficient-1)
        cfg_diagonal_coefficients(coefficient,channel)%ddr= &
            diagonal_components(component_offset+1:component_offset+2)
      end do
    end do
    if (cfg_full_dimension>max_full_dimension) then
      status=6
      return
    end if

    do coupling=1,cfg_number_of_couplings
      cfg_coupling_first(coupling)=coupling_first(coupling)+1
      cfg_coupling_second(coupling)=coupling_second(coupling)+1
      cfg_coupling_counts(coupling)=coupling_counts(coupling)
      if (cfg_coupling_first(coupling)<1 .or. &
          cfg_coupling_second(coupling)>cfg_number_of_channels .or. &
          cfg_coupling_first(coupling)>=cfg_coupling_second(coupling) .or. &
          cfg_coupling_counts(coupling)<1 .or. &
          cfg_coupling_counts(coupling)>max_coefficients) then
        status=5
        return
      end if
      do coefficient=1,cfg_coupling_counts(coupling)
        component_offset=2*((coupling-1)*max_coefficients+coefficient-1)
        cfg_coupling_coefficients(coefficient,coupling)%ddr= &
            coupling_components(component_offset+1:component_offset+2)
      end do
    end do

    basis_index=0
    do channel=1,cfg_number_of_channels
      do mJ=-cfg_channel_J(channel),cfg_channel_J(channel)
        basis_index=basis_index+1
        cfg_basis_channel(basis_index)=channel
        cfg_basis_J(basis_index)=cfg_channel_J(channel)
        cfg_basis_S(basis_index)=cfg_channel_S(channel)
        cfg_basis_l(basis_index)=cfg_channel_l(channel)
        cfg_basis_mJ(basis_index)=mJ
      end do
    end do

    cfg_block_basis=zero_complex_dd()
    do block=1,cfg_number_of_blocks
      cfg_block_dimensions(block)=block_dimensions(block)
      if (cfg_block_dimensions(block)<1 .or. &
          cfg_block_dimensions(block)>cfg_full_dimension) then
        status=8
        return
      end if
      do col=1,cfg_block_dimensions(block)
        do row=1,cfg_full_dimension
          component_offset=4*((block-1)*max_full_dimension* &
              max_full_dimension+(col-1)*max_full_dimension+row-1)
          cfg_block_basis(row,col,block)%ddc= &
              block_basis_components( &
                  component_offset+1:component_offset+4)
        end do
      end do
      call orthonormalize_block_dd(block,status)
      if (status/=0) return
    end do
    configured=.true.
  end subroutine luscherology_configure_dd_c

  subroutine kinematics_dd(u2,gamma,shift,ecm,elab)
    type(dd_real), intent(in) :: u2
    type(dd_real), intent(out) :: gamma,shift(3),ecm,elab
    type(dd_real) :: m1,m2,momentum_unit,p2,total_p2,scale,pi

    pi=ddpi()
    m1=cfg_m1_gev/cfg_hbarc
    m2=cfg_m2_gev/cfg_hbarc
    momentum_unit=2.d0*pi/cfg_L
    p2=momentum_unit*momentum_unit*u2
    ecm=sqrt(m1*m1+p2)+sqrt(m2*m2+p2)
    total_p2=real(cfg_dx*cfg_dx+cfg_dy*cfg_dy+cfg_dz*cfg_dz,c_double)* &
             momentum_unit*momentum_unit
    elab=sqrt(ecm*ecm+total_p2)
    gamma=elab/ecm
    scale=1.d0+(m1*m1-m2*m2)/(ecm*ecm)
    shift(1)=real(cfg_dx,c_double)*scale
    shift(2)=real(cfg_dy,c_double)*scale
    shift(3)=real(cfg_dz,c_double)*scale
  end subroutine kinematics_dd

  function zeta_lm_dd(l,m,shift,gamma,u2) result(value)
    integer, intent(in) :: l,m
    type(dd_real), intent(in) :: shift(3),gamma,u2
    type(dd_complex) :: value

    if (m>=0) then
      value=zeta_rgl_dd(l,m,shift,gamma,u2)
    else
      value=parity_dd(m)*conjg(zeta_rgl_dd(l,-m,shift,gamma,u2))
    end if
  end function zeta_lm_dd

  function w_lm_dd(l,m,shift,gamma,u2) result(value)
    integer, intent(in) :: l,m
    type(dd_real), intent(in) :: shift(3),gamma,u2
    type(dd_real) :: pi,zero
    type(dd_complex) :: u,value

    pi=ddpi()
    zero=0.d0
    u=sqrt(complex_dd(u2,zero))
    value=zeta_lm_dd(l,m,shift,gamma,u2)/ &
          (gamma*pi*sqrt(pi)*complex_integer_power_dd(u,l+1))
  end function w_lm_dd

  function diagonal_polynomial_dd(channel,p2) result(value)
    integer, intent(in) :: channel
    type(dd_real), intent(in) :: p2
    type(dd_real) :: value
    integer :: coefficient

    value=cfg_diagonal_coefficients(cfg_diagonal_counts(channel),channel)
    do coefficient=cfg_diagonal_counts(channel)-1,1,-1
      value=value*p2+cfg_diagonal_coefficients(coefficient,channel)
    end do
  end function diagonal_polynomial_dd

  function coupling_polynomial_dd(coupling,p2) result(value)
    integer, intent(in) :: coupling
    type(dd_real), intent(in) :: p2
    type(dd_real) :: value
    integer :: coefficient

    value=cfg_coupling_coefficients( &
        cfg_coupling_counts(coupling),coupling)
    do coefficient=cfg_coupling_counts(coupling)-1,1,-1
      value=value*p2+cfg_coupling_coefficients(coefficient,coupling)
    end do
  end function coupling_polynomial_dd

  function orbital_box_element_dd( &
      lp,mp,ell,em,zeta,u,normalization) result(value)
    integer, intent(in) :: lp,mp,ell,em
    type(dd_complex), intent(in) :: zeta(0:2*max_l,-2*max_l:2*max_l)
    type(dd_complex), intent(in) :: u
    type(dd_real), intent(in) :: normalization
    type(dd_complex) :: value
    type(dd_real) :: coefficient
    integer :: j,sm

    value=zero_complex_dd()
    do j=abs(lp-ell),lp+ell
      if (mod(lp+j+ell,2)/=0) cycle
      sm=mp-em
      if (abs(sm)>j) cycle
      coefficient=parity_dd(mp)* &
          sqrt(real((2*lp+1)*(2*j+1)*(2*ell+1),c_double))* &
          wigner_3j_dd(lp,j,ell,0,0,0)* &
          wigner_3j_dd(lp,j,ell,-mp,sm,em)
      value=value+coefficient*zeta(j,sm)* &
            complex_integer_power_dd(u,lp+ell-j)/normalization
    end do
  end function orbital_box_element_dd

  subroutine full_matrix_dd(u2,matrix,ecm,elab,gamma)
    type(dd_real), intent(in) :: u2
    type(dd_complex), intent(out) :: matrix(max_full_dimension,max_full_dimension)
    type(dd_real), intent(out) :: ecm,elab,gamma
    type(dd_complex) :: zeta(0:2*max_l,-2*max_l:2*max_l)
    type(dd_complex) :: value,u,zeta_positive,orbital_value
    type(dd_real) :: shift(3),pi,momentum_unit,p2
    type(dd_real) :: cgp,cg,zero,polynomial,normalization
    integer :: row,col,rank,m,lp,ell,Sp,S,totalJp,totalJ
    integer :: mJp,mJ,mS,mlp,ml
    integer :: channel,coupling,first,second

    matrix=zero_complex_dd()
    zeta=zero_complex_dd()
    call kinematics_dd(u2,gamma,shift,ecm,elab)
    zero=0.d0
    u=sqrt(complex_dd(u2,zero))
    do rank=0,2*cfg_lmax
      do m=0,rank
        zeta_positive=zeta_rgl_dd(rank,m,shift,gamma,u2)
        zeta(rank,m)=zeta_positive
        if (m>0) zeta(rank,-m)=parity_dd(m)*conjg(zeta_positive)
      end do
    end do
    pi=ddpi()
    normalization=gamma*pi*sqrt(pi)
    do row=1,cfg_full_dimension
      lp=cfg_basis_l(row)
      Sp=cfg_basis_S(row)
      totalJp=cfg_basis_J(row)
      mJp=cfg_basis_mJ(row)
      do col=1,cfg_full_dimension
        ell=cfg_basis_l(col)
        S=cfg_basis_S(col)
        totalJ=cfg_basis_J(col)
        mJ=cfg_basis_mJ(col)
        value=zero_complex_dd()
        if (Sp==S) then
          do mS=-S,S
            mlp=mJp-mS
            ml=mJ-mS
            if (abs(mlp)>lp .or. abs(ml)>ell) cycle
            cgp=clebsch_gordan_dd(lp,mlp,S,mS,totalJp,mJp)
            cg=clebsch_gordan_dd(ell,ml,S,mS,totalJ,mJ)
            if (cgp==0.d0 .or. cg==0.d0) cycle
            orbital_value=orbital_box_element_dd( &
                lp,mlp,ell,ml,zeta,u,normalization)
            value=value+cgp*cg*orbital_value
          end do
        end if
        matrix(row,col)=-value
      end do
    end do

    momentum_unit=2.d0*pi/cfg_L
    p2=momentum_unit*momentum_unit*u2
    do row=1,cfg_full_dimension
      channel=cfg_basis_channel(row)
      polynomial=diagonal_polynomial_dd(channel,p2)
      matrix(row,row)=matrix(row,row)+complex_dd( &
          polynomial/(momentum_unit**(2*cfg_basis_l(row)+1)),zero)
    end do
    do coupling=1,cfg_number_of_couplings
      first=cfg_coupling_first(coupling)
      second=cfg_coupling_second(coupling)
      polynomial=coupling_polynomial_dd(coupling,p2)
      do row=1,cfg_full_dimension
        if (cfg_basis_channel(row)/=first) cycle
        do col=1,cfg_full_dimension
          if (cfg_basis_channel(col)==second .and. &
              cfg_basis_mJ(row)==cfg_basis_mJ(col)) then
            matrix(row,col)=matrix(row,col)+complex_dd(polynomial,zero)
            matrix(col,row)=matrix(col,row)+complex_dd(polynomial,zero)
          end if
        end do
      end do
    end do
  end subroutine full_matrix_dd

  subroutine reduced_matrix_dd( &
      u2,block,reduced,dimension,ecm,elab,gamma)
    type(dd_real), intent(in) :: u2
    integer, intent(in) :: block
    type(dd_complex), intent(out) :: reduced( &
        max_full_dimension,max_full_dimension)
    integer, intent(out) :: dimension
    type(dd_real), intent(out) :: ecm,elab,gamma
    type(dd_complex) :: full(max_full_dimension,max_full_dimension)
    type(dd_complex) :: value,upper_value,lower_value
    type(dd_real) :: zero,two
    integer :: row,col,i,j

    call full_matrix_dd(u2,full,ecm,elab,gamma)
    dimension=cfg_block_dimensions(block)
    reduced=zero_complex_dd()
    do row=1,dimension
      do col=1,dimension
        value=zero_complex_dd()
        do i=1,cfg_full_dimension
          do j=1,cfg_full_dimension
            value=value+conjg(cfg_block_basis(i,row,block))* &
                  full(i,j)*cfg_block_basis(j,col,block)
          end do
        end do
        reduced(row,col)=value
      end do
    end do

    zero=0.d0
    two=2.d0
    do row=1,dimension
      reduced(row,row)=complex_dd(ddreal(reduced(row,row)),zero)
      do col=row+1,dimension
        upper_value=reduced(row,col)
        lower_value=reduced(col,row)
        value=(upper_value+conjg(lower_value))/two
        reduced(row,col)=value
        reduced(col,row)=conjg(value)
      end do
    end do
  end subroutine reduced_matrix_dd

  function scaled_determinant_dd(matrix,dimension) result(determinant)
    type(dd_complex), intent(in) :: matrix( &
        max_full_dimension,max_full_dimension)
    integer, intent(in) :: dimension
    type(dd_complex) :: determinant
    type(dd_complex) :: work(max_full_dimension,max_full_dimension)
    type(dd_complex) :: pivot,factor,temp
    type(dd_real) :: scale,pivot_abs,candidate_abs,one,zero
    integer :: row,col,k,pivot_row

    one=1.d0
    zero=0.d0
    work=matrix
    determinant=complex_dd(one,zero)
    do row=1,dimension
      scale=0.d0
      do col=1,dimension
        scale=max(scale,abs(work(row,col)))
      end do
      if (scale==0.d0) then
        determinant=zero_complex_dd()
        return
      end if
      do col=1,dimension
        work(row,col)=work(row,col)/scale
      end do
    end do
    do col=1,dimension
      pivot_row=col
      pivot_abs=abs(work(col,col))
      do row=col+1,dimension
        candidate_abs=abs(work(row,col))
        if (candidate_abs>pivot_abs) then
          pivot_abs=candidate_abs
          pivot_row=row
        end if
      end do
      if (pivot_abs==0.d0) then
        determinant=zero_complex_dd()
        return
      end if
      if (pivot_row/=col) then
        do k=1,dimension
          temp=work(col,k)
          work(col,k)=work(pivot_row,k)
          work(pivot_row,k)=temp
        end do
        determinant=-determinant
      end if
      pivot=work(col,col)
      determinant=determinant*pivot
      do row=col+1,dimension
        factor=work(row,col)/pivot
        do k=col+1,dimension
          work(row,k)=work(row,k)-factor*work(col,k)
        end do
      end do
    end do
  end function scaled_determinant_dd

  subroutine determinant_dd(u2,block,determinant,ecm,elab,gamma)
    type(dd_real), intent(in) :: u2
    integer, intent(in) :: block
    type(dd_complex), intent(out) :: determinant
    type(dd_real), intent(out) :: ecm,elab,gamma
    type(dd_complex) :: reduced(max_full_dimension,max_full_dimension)
    integer :: dimension

    call reduced_matrix_dd( &
        u2,block,reduced,dimension,ecm,elab,gamma)
    determinant=scaled_determinant_dd(reduced,dimension)
  end subroutine determinant_dd

  integer function real_sign_dd(value)
    type(dd_complex), intent(in) :: value
    type(dd_real) :: real_part

    real_part=ddreal(value)
    if (real_part>0.d0) then
      real_sign_dd=1
    else if (real_part<0.d0) then
      real_sign_dd=-1
    else
      real_sign_dd=0
    end if
  end function real_sign_dd

  subroutine luscherology_full_matrix_dd_c( &
      output,u2_components,dimension,status) bind(C)
    real(c_double), intent(out) :: output(*)
    real(c_double), intent(in) :: u2_components(2)
    integer(c_int), intent(out) :: dimension,status
    type(dd_real) :: u2,ecm,elab,gamma_boost
    type(dd_complex) :: matrix(max_full_dimension,max_full_dimension)
    integer :: row,col,offset

    status=0
    dimension=0
    if (.not.configured) then
      status=20
      return
    end if
    u2%ddr=u2_components
    call full_matrix_dd(u2,matrix,ecm,elab,gamma_boost)
    dimension=cfg_full_dimension
    do row=1,cfg_full_dimension
      do col=1,cfg_full_dimension
        offset=4*((row-1)*max_full_dimension+col-1)
        output(offset+1:offset+4)=matrix(row,col)%ddc
      end do
    end do
  end subroutine luscherology_full_matrix_dd_c

  subroutine luscherology_determinant_dd_c( &
      output,u2_components,block_index,status) bind(C)
    real(c_double), intent(out) :: output(2,2)
    real(c_double), intent(in) :: u2_components(2)
    integer(c_int), value, intent(in) :: block_index
    integer(c_int), intent(out) :: status
    type(dd_real) :: u2,ecm,elab,gamma_boost,real_part,imaginary_part
    type(dd_complex) :: determinant
    integer :: block

    output=0.d0
    status=0
    if (.not.configured) then
      status=20
      return
    end if
    block=block_index+1
    if (block<1 .or. block>cfg_number_of_blocks) then
      status=21
      return
    end if
    u2%ddr=u2_components
    call determinant_dd(u2,block,determinant,ecm,elab,gamma_boost)
    real_part=ddreal(determinant)
    imaginary_part=aimag(determinant)
    output(:,1)=real_part%ddr
    output(:,2)=imaginary_part%ddr
  end subroutine luscherology_determinant_dd_c

  subroutine luscherology_refine_dd_c( &
      output,seed_components,radius_components,block_index, &
      irrep_dimension,status) bind(C)
    real(c_double), intent(out) :: output(2,7)
    real(c_double), intent(in) :: seed_components(2),radius_components(2)
    integer(c_int), value, intent(in) :: block_index,irrep_dimension
    integer(c_int), intent(out) :: status
    type(dd_real) :: seed,radius,lo,hi,mid,tolerance,one,ratio
    type(dd_real) :: x1,x2,f1,f2
    type(dd_real) :: ecm,elab,gamma_boost,p2,pi,Ecm_GeV,Elab_GeV
    type(dd_real) :: determinant_real,determinant_imag
    type(dd_real) :: unused_ecm,unused_elab,unused_gamma
    type(dd_complex) :: determinant1,determinant2,determinant
    type(dd_complex) :: flo,fhi,fmid
    type(dd_complex) :: full(max_full_dimension,max_full_dimension)
    integer :: iteration,block,sign_lo,sign_hi,sign_mid

    output=0.d0
    status=0
    if (.not.configured) then
      status=20
      return
    end if
    block=block_index+1
    if (block<1 .or. block>cfg_number_of_blocks) then
      status=21
      return
    end if
    seed%ddr=seed_components
    radius%ddr=radius_components
    if (radius<=0.d0) then
      status=22
      return
    end if
    if (irrep_dimension<1) then
      status=23
      return
    end if
    one=1.d0
    lo=seed-radius
    hi=seed+radius
    tolerance='1e-27'
    if (mod(irrep_dimension,2)==1) then
      call full_matrix_dd(lo,full,unused_ecm,unused_elab,unused_gamma)
      flo=scaled_determinant_dd(full,cfg_full_dimension)
      call full_matrix_dd(hi,full,unused_ecm,unused_elab,unused_gamma)
      fhi=scaled_determinant_dd(full,cfg_full_dimension)
      sign_lo=real_sign_dd(flo)
      sign_hi=real_sign_dd(fhi)
      if (sign_lo*sign_hi<=0) then
        do iteration=1,200
          mid=(lo+hi)/2.d0
          call full_matrix_dd( &
              mid,full,unused_ecm,unused_elab,unused_gamma)
          fmid=scaled_determinant_dd(full,cfg_full_dimension)
          sign_mid=real_sign_dd(fmid)
          if (sign_mid==0) then
            lo=mid
            hi=mid
            exit
          else if (sign_lo*sign_mid<=0) then
            hi=mid
            fhi=fmid
            sign_hi=sign_mid
          else
            lo=mid
            flo=fmid
            sign_lo=sign_mid
          end if
          if (abs(hi-lo)<tolerance*max(one,abs(mid))) exit
        end do
        mid=(lo+hi)/2.d0
        go to 100
      end if
    end if

    ratio=(sqrt(5.d0)-one)/2.d0
    x1=hi-ratio*(hi-lo)
    x2=lo+ratio*(hi-lo)
    call full_matrix_dd(x1,full,unused_ecm,unused_elab,unused_gamma)
    determinant1=scaled_determinant_dd(full,cfg_full_dimension)
    f1=abs(determinant1)
    call full_matrix_dd(x2,full,unused_ecm,unused_elab,unused_gamma)
    determinant2=scaled_determinant_dd(full,cfg_full_dimension)
    f2=abs(determinant2)
    do iteration=1,200
      if (f1>f2) then
        lo=x1
        x1=x2
        f1=f2
        x2=lo+ratio*(hi-lo)
        call full_matrix_dd(x2,full,unused_ecm,unused_elab,unused_gamma)
        determinant2=scaled_determinant_dd(full,cfg_full_dimension)
        f2=abs(determinant2)
      else
        hi=x2
        x2=x1
        f2=f1
        x1=hi-ratio*(hi-lo)
        call full_matrix_dd(x1,full,unused_ecm,unused_elab,unused_gamma)
        determinant1=scaled_determinant_dd(full,cfg_full_dimension)
        f1=abs(determinant1)
      end if
      if (abs(hi-lo)<tolerance*max(one,abs((hi+lo)/2.d0))) exit
    end do
    if (f1<f2) then
      mid=x1
    else
      mid=x2
    end if
100 continue
    call full_matrix_dd(mid,full,ecm,elab,gamma_boost)
    determinant=scaled_determinant_dd(full,cfg_full_dimension)

    pi=ddpi()
    p2=(2.d0*pi/cfg_L)**2*mid
    Ecm_GeV=ecm*cfg_hbarc
    Elab_GeV=elab*cfg_hbarc
    determinant_real=ddreal(determinant)
    determinant_imag=aimag(determinant)
    output(:,1)=mid%ddr
    output(:,2)=p2%ddr
    output(:,3)=Ecm_GeV%ddr
    output(:,4)=Elab_GeV%ddr
    output(:,5)=gamma_boost%ddr
    output(:,6)=determinant_real%ddr
    output(:,7)=determinant_imag%ddr
  end subroutine luscherology_refine_dd_c

end module luscherology_dd_module
