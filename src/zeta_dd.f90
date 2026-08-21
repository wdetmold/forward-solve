module zeta_dd_module
  use iso_c_binding
  use ddmodule
  implicit none
  private
  public :: zeta_rgl_dd, zeta_rgl_dd_c, dd_real_from_string_c
  public :: dd_benchmark_mul_add_c, dd_benchmark_exp_c
  public :: dd_benchmark_complex_exp_c

  integer, parameter :: dk = c_double
  integer, parameter :: nq = 64
  integer, parameter :: max_shell = 1024

contains

  function harmonic_norm_dd(l, m) result(norm)
    integer, intent(in) :: l, m
    type(dd_real) :: norm, numerator, denominator, pi
    integer :: k

    pi = ddpi()
    numerator = real(2*l+1,dk)
    do k = 2, l-m
      numerator = numerator*real(k,dk)
    end do
    denominator = 4.d0*pi
    do k = 2, l+m
      denominator = denominator*real(k,dk)
    end do
    norm = sqrt(numerator/denominator)
  end function harmonic_norm_dd

  function solid_harmonic_dd(l, m, x, y, z, norm) result(value)
    integer, intent(in) :: l, m
    type(dd_real), intent(in) :: x, y, z, norm
    type(dd_complex) :: value, qprev, qcurr, qnext, xy
    type(dd_real) :: r2
    integer :: k, ell

    xy%ddc(1:2) = x%ddr
    xy%ddc(3:4) = y%ddr
    qcurr = cmplx(1.d0,0.d0,dk)
    r2 = x*x+y*y+z*z
    do k = 1, m
      qcurr = qcurr*xy
    end do
    do k = 1, m
      qcurr = qcurr*real(2*k-1,dk)
    end do
    if (mod(m,2)/=0) qcurr = -qcurr
    if (l>m) then
      qprev = qcurr
      qcurr = real(2*m+1,dk)*z*qcurr
      do ell = m+2, l
        qnext = (real(2*ell-1,dk)*z*qcurr - &
                 real(ell+m-1,dk)*r2*qprev)/real(ell-m,dk)
        qprev = qcurr
        qcurr = qnext
      end do
    end if
    value = norm*qcurr
  end function solid_harmonic_dd

  function lzero_dd(usq) result(value)
    type(dd_real), intent(in) :: usq
    type(dd_real) :: value, term, addition, threshold, tolerance, one
    integer :: n, converged

    tolerance = '1e-27'
    one = 1.d0
    value = -1.d0
    term = 1.d0
    converged = 0
    do n = 1, 100000
      term = term*usq/real(n,dk)
      addition = term/real(2*n-1,dk)
      value = value+addition
      threshold = max(tolerance,tolerance*max(one,abs(value)))
      if (abs(addition)<threshold) then
        converged = converged+1
        if (converged>=3) return
      else
        converged = 0
      end if
    end do
    error stop 'zeta DD l=0 term failed to converge'
  end function lzero_dd

  subroutine legendre_pair_dd(n, x, pn, pnm1)
    integer, intent(in) :: n
    type(dd_real), intent(in) :: x
    type(dd_real), intent(out) :: pn, pnm1
    type(dd_real) :: p0, p1, pnext
    integer :: k

    p0 = 1.d0
    if (n==0) then
      pn = p0
      pnm1 = 0.d0
      return
    end if
    p1 = x
    if (n==1) then
      pn = p1
      pnm1 = p0
      return
    end if
    do k = 2, n
      pnext = (real(2*k-1,dk)*x*p1-real(k-1,dk)*p0)/real(k,dk)
      p0 = p1
      p1 = pnext
    end do
    pn = p1
    pnm1 = p0
  end subroutine legendre_pair_dd

  subroutine gauss_legendre_dd(points, weights)
    type(dd_real), intent(out) :: points(nq), weights(nq)
    type(dd_real) :: x, pn, pnm1, derivative, delta, pi, tolerance
    integer :: i, iteration

    pi = ddpi()
    tolerance = '1e-29'
    do i = 1, (nq+1)/2
      x = cos(pi*(real(i,dk)-0.25d0)/(real(nq,dk)+0.5d0))
      do iteration = 1, 160
        call legendre_pair_dd(nq,x,pn,pnm1)
        derivative = real(nq,dk)*(x*pn-pnm1)/(x*x-1.d0)
        delta = pn/derivative
        x = x-delta
        if (abs(delta)<tolerance) exit
      end do
      if (iteration>160) error stop 'zeta DD quadrature failed'
      call legendre_pair_dd(nq,x,pn,pnm1)
      derivative = real(nq,dk)*(x*pn-pnm1)/(x*x-1.d0)
      weights(i) = 1.d0/((1.d0-x*x)*derivative*derivative)
      weights(nq+1-i) = weights(i)
      points(nq+1-i) = (1.d0+x)/2.d0
      points(i) = 1.d0-points(nq+1-i)
    end do
  end subroutine gauss_legendre_dd

  subroutine quadrature_cache_path_dd(path)
    character(len=*), intent(out) :: path
    character(len=512) :: directory
    integer :: length,status

    call get_environment_variable( &
        'LUSCHEROLOGY_ZETA_CACHE_DIR',directory,length,status)
    if (status/=0 .or. length<=0) then
      call get_environment_variable( &
          'TWOHADRONSINBOX_ZETA_CACHE_DIR',directory,length,status)
    end if
    if (status==0 .and. length>0) then
      if (directory(length:length)=='/') then
        path=directory(:length)//'zeta_gl_dd_n64_v1.bin'
      else
        path=directory(:length)//'/zeta_gl_dd_n64_v1.bin'
      end if
    else
      path='zeta_gl_dd_n64_v1.bin'
    end if
  end subroutine quadrature_cache_path_dd

  logical function load_gauss_legendre_dd(points,weights)
    type(dd_real), intent(out) :: points(nq),weights(nq)
    real(c_double) :: point_components(2,nq),weight_components(2,nq)
    character(len=512) :: path
    character(len=8) :: magic
    integer(c_int) :: stored_nq
    integer :: unit,status,k

    load_gauss_legendre_dd=.false.
    call quadrature_cache_path_dd(path)
    open(newunit=unit,file=trim(path),access='stream',form='unformatted', &
         status='old',action='read',iostat=status)
    if (status/=0) return
    read(unit,iostat=status) magic,stored_nq,point_components,weight_components
    close(unit)
    if (status/=0 .or. magic/='ZDDGL001' .or. stored_nq/=nq) return
    do k=1,nq
      points(k)%ddr=point_components(:,k)
      weights(k)%ddr=weight_components(:,k)
      if (.not.(points(k)>0.d0 .and. points(k)<1.d0)) return
      if (.not.(weights(k)>0.d0)) return
    end do
    load_gauss_legendre_dd=.true.
  end function load_gauss_legendre_dd

  subroutine save_gauss_legendre_dd(points,weights)
    type(dd_real), intent(in) :: points(nq),weights(nq)
    real(c_double) :: point_components(2,nq),weight_components(2,nq)
    character(len=512) :: path
    character(len=8), parameter :: magic='ZDDGL001'
    integer(c_int), parameter :: stored_nq=nq
    integer :: unit,status,k

    do k=1,nq
      point_components(:,k)=points(k)%ddr
      weight_components(:,k)=weights(k)%ddr
    end do
    call quadrature_cache_path_dd(path)
    open(newunit=unit,file=trim(path),access='stream',form='unformatted', &
         status='replace',action='write',iostat=status)
    if (status/=0) return
    write(unit,iostat=status) magic,stored_nq,point_components,weight_components
    close(unit)
  end subroutine save_gauss_legendre_dd

  subroutine cached_gauss_legendre_dd(points,weights)
    type(dd_real), intent(out) :: points(nq),weights(nq)
    type(dd_real), save :: cached_points(nq),cached_weights(nq)
    logical, save :: initialized=.false.

    if (.not.initialized) then
      if (.not.load_gauss_legendre_dd(cached_points,cached_weights)) then
        call gauss_legendre_dd(cached_points,cached_weights)
        call save_gauss_legendre_dd(cached_points,cached_weights)
      end if
      initialized=.true.
    end if
    points=cached_points
    weights=cached_weights
  end subroutine cached_gauss_legendre_dd

  function lower_term_dd(l,m,n1,n2,n3,shift,gamma_boost,usq,ss,norm) result(value)
    integer, intent(in) :: l,m,n1,n2,n3
    type(dd_real), intent(in) :: shift(3),gamma_boost,usq,ss,norm
    type(dd_complex) :: value
    type(dd_real) :: x,y,z,r2,denominator,alpha,b(3),zb
    integer :: k

    if (ss==0.d0) then
      x=real(n1,dk); y=real(n2,dk); z=real(n3,dk)
    else
      do k=1,3
        b(k)=-shift(k)/(2.d0*gamma_boost)
      end do
      alpha=4.d0*gamma_boost*(1.d0-gamma_boost)/ss
      zb=1.d0+alpha*(real(n1,dk)*b(1)+real(n2,dk)*b(2)+real(n3,dk)*b(3))
      x=real(n1,dk)+zb*b(1)
      y=real(n2,dk)+zb*b(2)
      z=real(n3,dk)+zb*b(3)
    end if
    r2=x*x+y*y+z*z
    denominator=r2-usq
    if (denominator==0.d0) error stop 'zeta DD evaluated at a pole'
    value=solid_harmonic_dd(l,m,x,y,z,norm)*exp(-denominator)/denominator
  end function lower_term_dd

  subroutine upper_geometry_dd(value,r2,l,m,n1,n2,n3,shift, &
                               gamma_boost,ss,norm)
    integer, intent(in) :: l,m,n1,n2,n3
    type(dd_real), intent(in) :: shift(3),gamma_boost,ss,norm
    type(dd_complex), intent(out) :: value
    type(dd_real), intent(out) :: r2
    type(dd_complex) :: phase,argument
    type(dd_real) :: x,y,z,dot,alpha,pi,angle

    pi=ddpi()
    x=real(n1,dk); y=real(n2,dk); z=real(n3,dk)
    phase=cmplx(1.d0,0.d0,dk)
    if (ss/=0.d0) then
      dot=real(n1,dk)*shift(1)+real(n2,dk)*shift(2)+real(n3,dk)*shift(3)
      argument%ddc(1:2)=0.d0
      angle=pi*dot
      argument%ddc(3:4)=angle%ddr
      phase=exp(argument)
      alpha=(gamma_boost-1.d0)/ss
      dot=alpha*dot
      x=x+dot*shift(1)
      y=y+dot*shift(2)
      z=z+dot*shift(3)
    end if
    r2=x*x+y*y+z*z
    value=phase*solid_harmonic_dd(l,m,x,y,z,norm)
  end subroutine upper_geometry_dd

  subroutine add_lower_shell_dd(addition,shell,l,m,shift,gamma_boost,usq,ss,norm,exclude_origin)
    type(dd_complex), intent(out) :: addition
    integer, intent(in) :: shell,l,m
    type(dd_real), intent(in) :: shift(3),gamma_boost,usq,ss,norm
    logical, intent(in) :: exclude_origin
    integer :: a1,a2,a3,n1,n2,n3,step1,step2,step3

    addition=cmplx(0.d0,0.d0,dk)
    do a3=0,shell
      step3=merge(2*a3,1,a3/=0)
      do a2=0,shell-a3
        step2=merge(2*a2,1,a2/=0)
        a1=shell-a3-a2
        step1=merge(2*a1,1,a1/=0)
        do n1=-a1,a1,step1
          do n2=-a2,a2,step2
            do n3=-a3,a3,step3
              if (exclude_origin .and. n1==0 .and. n2==0 .and. n3==0) cycle
              addition=addition+lower_term_dd(l,m,n1,n2,n3,shift,gamma_boost,usq,ss,norm)
            end do
          end do
        end do
      end do
    end do
  end subroutine add_lower_shell_dd

  subroutine add_upper_shell_dd(addition,shell,l,m,shift,gamma_boost, &
                                ss,points,norm)
    type(dd_complex), intent(out) :: addition(nq)
    integer, intent(in) :: shell,l,m
    type(dd_real), intent(in) :: shift(3),gamma_boost,ss,points(nq),norm
    type(dd_complex) :: base
    type(dd_real) :: r2,pi_squared
    integer :: a1,a2,a3,n1,n2,n3,step1,step2,step3,k

    pi_squared=ddpi()**2
    do k=1,nq
      addition(k)=cmplx(0.d0,0.d0,dk)
    end do
    do a3=0,shell
      step3=merge(2*a3,1,a3/=0)
      do a2=0,shell-a3
        step2=merge(2*a2,1,a2/=0)
        a1=shell-a3-a2
        step1=merge(2*a1,1,a1/=0)
        do n1=-a1,a1,step1
          do n2=-a2,a2,step2
            do n3=-a3,a3,step3
              if (n1==0 .and. n2==0 .and. n3==0) cycle
              call upper_geometry_dd( &
                  base,r2,l,m,n1,n2,n3,shift,gamma_boost,ss,norm)
              do k=1,nq
                addition(k)=addition(k)+ &
                    base*exp(-pi_squared*r2/points(k))
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine add_upper_shell_dd

  function lower_sum_dd(l,m,shift,gamma_boost,usq,ss,norm) result(value)
    integer, intent(in) :: l,m
    type(dd_real), intent(in) :: shift(3),gamma_boost,usq,ss,norm
    type(dd_complex) :: value,addition
    type(dd_real) :: threshold,tolerance,shift_max
    integer :: shell,minimum_shell,converged,k
    logical :: exclude_origin

    tolerance='1e-27'
    shift_max=0.d0
    do k=1,3
      shift_max=max(shift_max,abs(shift(k)))
    end do
    minimum_shell=ceiling(dble(max(shift_max,sqrt(abs(usq)))))+6
    exclude_origin=ss==0.d0 .and. usq==0.d0 .and. l/=0
    value=cmplx(0.d0,0.d0,dk)
    do shell=0,minimum_shell
      call add_lower_shell_dd(addition,shell,l,m,shift,gamma_boost,usq,ss,norm,exclude_origin)
      value=value+addition
    end do
    converged=0
    do shell=minimum_shell+1,max_shell
      call add_lower_shell_dd(addition,shell,l,m,shift,gamma_boost,usq,ss,norm,exclude_origin)
      value=value+addition
      threshold=max(tolerance,tolerance*abs(value))
      if (abs(addition)<threshold) then
        converged=converged+1
        if (converged>=3) return
      else
        converged=0
      end if
    end do
    error stop 'zeta DD lower sum failed to converge'
  end function lower_sum_dd

  function upper_sum_dd(l,m,shift,gamma_boost,usq,ss,norm) result(value)
    integer, intent(in) :: l,m
    type(dd_real), intent(in) :: shift(3),gamma_boost,usq,ss,norm
    type(dd_complex) :: value,shell_sum(nq),t_sum(nq),imaginary_unit
    type(dd_real) :: points(nq),weights(nq),threshold,tolerance,denominator,pi
    type(dd_real) :: sum_magnitude,shell_magnitude
    integer :: k,shell,converged

    tolerance='1e-27'
    call cached_gauss_legendre_dd(points,weights)
    value=cmplx(0.d0,0.d0,dk)
    do k=1,nq
      t_sum(k)=cmplx(0.d0,0.d0,dk)
    end do
    do shell=1,6
      call add_upper_shell_dd( &
          shell_sum,shell,l,m,shift,gamma_boost,ss,points,norm)
      do k=1,nq
        t_sum(k)=t_sum(k)+shell_sum(k)
      end do
    end do
    converged=0
    do shell=7,max_shell
      call add_upper_shell_dd( &
          shell_sum,shell,l,m,shift,gamma_boost,ss,points,norm)
      sum_magnitude=0.d0
      shell_magnitude=0.d0
      do k=1,nq
        t_sum(k)=t_sum(k)+shell_sum(k)
        sum_magnitude=max(sum_magnitude,abs(t_sum(k)))
        shell_magnitude=max(shell_magnitude,abs(shell_sum(k)))
      end do
      threshold=max(tolerance,tolerance*sum_magnitude)
      if (shell_magnitude<threshold) then
        converged=converged+1
        if (converged>=3) exit
      else
        converged=0
      end if
    end do
    if (shell>max_shell) error stop 'zeta DD upper sum failed to converge'
    do k=1,nq
      denominator=points(k)**(l+1)*sqrt(points(k))
      value=value+weights(k)*t_sum(k)*exp(points(k)*usq)/denominator
    end do
    pi=ddpi()
    value=value*pi**(l+1)*sqrt(pi)
    if (ss/=0.d0) value=value*gamma_boost
    imaginary_unit=cmplx(0.d0,1.d0,dk)
    do k=1,l
      value=value*imaginary_unit
    end do
    if (l==0) then
      if (ss==0.d0) then
        value=value+pi*lzero_dd(usq)
      else
        value=value+gamma_boost*pi*lzero_dd(usq)
      end if
    end if
  end function upper_sum_dd

  function zeta_rgl_dd(l,m,shift,gamma_boost,usq) result(value)
    integer, intent(in) :: l,m
    type(dd_real), intent(in) :: shift(3),gamma_boost,usq
    type(dd_complex) :: value
    type(dd_real) :: ss,norm

    if (l<0 .or. l>12 .or. m<0 .or. m>l) &
      error stop 'zeta DD requires 0 <= m <= l <= 12'
    ss=shift(1)*shift(1)+shift(2)*shift(2)+shift(3)*shift(3)
    if (ss==0.d0 .and. (mod(l,2)==1 .or. mod(m,4)/=0 .or. l==2)) then
      value=cmplx(0.d0,0.d0,dk)
      return
    end if
    norm=harmonic_norm_dd(l,m)
    value=lower_sum_dd(l,m,shift,gamma_boost,usq,ss,norm)+ &
          upper_sum_dd(l,m,shift,gamma_boost,usq,ss,norm)
  end function zeta_rgl_dd

  subroutine zeta_rgl_dd_c(output,l,m,shift_components,gamma_components,usq_components) bind(C)
    integer(c_int), value, intent(in) :: l,m
    real(c_double), intent(out) :: output(4)
    real(c_double), intent(in) :: shift_components(2,3),gamma_components(2),usq_components(2)
    type(dd_real) :: shift(3),gamma_boost,usq
    type(dd_complex) :: value
    integer :: k

    do k=1,3
      shift(k)%ddr=shift_components(:,k)
    end do
    gamma_boost%ddr=gamma_components
    usq%ddr=usq_components
    value=zeta_rgl_dd(l,m,shift,gamma_boost,usq)
    output=value%ddc
  end subroutine zeta_rgl_dd_c

  subroutine dd_real_from_string_c(output,input,length) bind(C)
    real(c_double), intent(out) :: output(2)
    character(c_char), intent(in) :: input(*)
    integer(c_int), value, intent(in) :: length
    character(len=96) :: text
    type(dd_real) :: value
    integer :: k

    if (length<1 .or. length>len(text)) error stop 'invalid DD input length'
    text=' '
    do k=1,length
      text(k:k)=input(k)
    end do
    value=text
    output=value%ddr
  end subroutine dd_real_from_string_c

  subroutine dd_benchmark_mul_add_c(output,iterations) bind(C)
    real(c_double), intent(out) :: output(2)
    integer(c_int), value, intent(in) :: iterations
    type(dd_real) :: value,scale,addend
    integer :: k

    value='0.125'
    scale='1.000000000000000000000000000000001'
    addend='0.000000000000000000000000000000001'
    do k=1,iterations
      value=value*scale+addend
    end do
    output=value%ddr
  end subroutine dd_benchmark_mul_add_c

  subroutine dd_benchmark_exp_c(output,iterations) bind(C)
    real(c_double), intent(out) :: output(2)
    integer(c_int), value, intent(in) :: iterations
    type(dd_real) :: argument,step,limit,reset,value
    integer :: k

    reset='0.125'
    argument=reset
    step='0.000001'
    limit='0.225'
    value=0.d0
    do k=1,iterations
      value=value+exp(argument)
      argument=argument+step
      if (argument>limit) argument=reset
    end do
    output=value%ddr
  end subroutine dd_benchmark_exp_c

  subroutine dd_benchmark_complex_exp_c(output,iterations) bind(C)
    real(c_double), intent(out) :: output(4)
    integer(c_int), value, intent(in) :: iterations
    type(dd_real) :: real_part,imag_part,step,limit,reset
    type(dd_complex) :: argument,value
    integer :: k

    reset='0.125'
    real_part=reset
    imag_part='0.25'
    step='0.000001'
    limit='0.225'
    value=cmplx(0.d0,0.d0,dk)
    do k=1,iterations
      argument%ddc(1:2)=real_part%ddr
      argument%ddc(3:4)=imag_part%ddr
      value=value+exp(argument)
      real_part=real_part+step
      if (real_part>limit) real_part=reset
    end do
    output=value%ddc
  end subroutine dd_benchmark_complex_exp_c

end module zeta_dd_module
