program analisis_harmonik_pasut
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  integer, parameter :: nmax = 50000
  integer, parameter :: nkmax = 5, npmax = 2*nkmax + 1
  real(dp), parameter :: pi = 3.141592653589793d0

  character(len=3) :: nama(nkmax)
  real(dp) :: kec(nkmax)
  real(dp) :: t(nmax), h(nmax), hp
  real(dp) :: ata(npmax,npmax), atb(npmax), x(npmax), r(npmax)
  real(dp) :: amp(nkmax), fase(nkmax), arg, z0, rmse, formzahl, hari, menit0, menit
  integer :: i, j, k, n, nk, np, ios
  integer :: tgl, bln, thn, jam, mnt
  character(len=200) :: nf, baris
  character(len=16) :: s1, s2
  character(len=8) :: sn
  logical :: ada

  ! ---- 1. Baca data (format: dd/mm/yyyy hh:mm <tab> elevasi [m]) ----
  nf = 'C:\MSDEV\DATAPASUTWEB.txt'
  inquire(file=nf, exist=ada)
  if (.not. ada) then
     print *, 'File TIDAK ditemukan di: ', trim(nf)
     stop
  end if
  open(10, file=nf, status='old', iostat=ios)
  if (ios /= 0) then
     print *, 'ERROR: gagal membuka file, kode ios =', ios
     stop
  end if

  ! Lewati 2 baris judul
  read(10,'(A)') baris
  read(10,'(A)') baris

  n = 0
  menit0 = 0.0d0
  do
     read(10,'(A)', iostat=ios) baris
     if (ios /= 0) exit
     if (len_trim(baris) < 18) cycle
     read(baris(1:16),'(I2,1X,I2,1X,I4,1X,I2,1X,I2)', iostat=ios) tgl, bln, thn, jam, mnt
     if (ios /= 0) cycle
     if (n == nmax) then
        print *, 'Data melebihi nmax, perbesar nilai nmax'
        stop
     end if
     read(baris(18:),*, iostat=ios) h(n+1)
     if (ios /= 0) cycle
     n = n + 1
     menit = dble(hari_julian(tgl, bln, thn)) * 1440.0d0 + jam*60 + mnt
     if (n == 1) menit0 = menit
     t(n) = (menit - menit0) / 60.0d0      ! jam sejak data pertama
  end do
  close(10)

  if (n < 10) then
     print *, 'Data terbaca terlalu sedikit: ', n
     stop
  end if
  hari = (t(n) - t(1)) / 24.0d0
  write(sn,'(I6)') n
  print '(1X,A)', 'Jumlah data   : '//trim(adjustl(sn))//' titik'
  call angka(t(n)-t(1), 2, s1)
  print '(1X,A)', 'Panjang rekam : '//trim(s1)//' jam'

  ! ---- 2. Pilih konstituen sesuai panjang data ----
  if (hari >= 14.77d0) then
     nk = 5
     nama = (/ 'M2 ','S2 ','K1 ','O1 ','M4 ' /)
     kec = (/ 28.9841042d0, 30.0000000d0, 15.0410686d0, &
              13.9430356d0, 57.9682084d0 /)
  else
     nk = 3
     nama = (/ 'M2 ','K1 ','M4 ','   ','   ' /)
     kec = (/ 28.9841042d0, 15.0410686d0, 57.9682084d0, 0.0d0, 0.0d0 /)
     print *, 'PERINGATAN: data < 15 hari, S2 dan O1 tidak dapat dipisahkan.'
     print *, 'Hasil hanya pendekatan untuk periode data ini.'
  end if
  np = 2*nk + 1

  ! ---- 3. Susun persamaan normal ----
  ata = 0.0d0
  atb = 0.0d0
  do i = 1, n
     r(1) = 1.0d0
     do k = 1, nk
        arg = kec(k) * t(i) * pi / 180.0d0
        r(2*k)   = cos(arg)
        r(2*k+1) = sin(arg)
     end do
     do j = 1, np
        atb(j) = atb(j) + r(j) * h(i)
        ata(1:np,j) = ata(1:np,j) + r(1:np) * r(j)
     end do
  end do

  ! ---- 4. Selesaikan sistem linear ----
  call gauss(np, ata(1:np,1:np), atb(1:np), x(1:np))

  ! ---- 5. Amplitudo dan fase ----
  z0 = x(1)
  do k = 1, nk
     amp(k)  = sqrt(x(2*k)**2 + x(2*k+1)**2)
     fase(k) = atan2(x(2*k+1), x(2*k)) * 180.0d0 / pi
     if (fase(k) < 0.0d0) fase(k) = fase(k) + 360.0d0
  end do

  ! ---- 6. Prediksi dan RMSE ----
  rmse = 0.0d0
  do i = 1, n
     hp = z0
     do k = 1, nk
        arg = kec(k) * t(i) * pi / 180.0d0
        hp = hp + x(2*k)*cos(arg) + x(2*k+1)*sin(arg)
     end do
     rmse = rmse + (h(i) - hp)**2
  end do
  rmse = sqrt(rmse / n)

  ! ---- 7. Formzahl: (K1+O1)/(M2+S2) ----
  if (nk == 5) then
     formzahl = (amp(3) + amp(4)) / (amp(1) + amp(2))
  else
     formzahl = amp(2) / amp(1)
  end if

  ! ---- 8. Output ----
  print *
  call angka(z0, 4, s1)
  print '(1X,A)', 'Z0 (MSL)     : '//trim(s1)//' m'
  print *
  print '(1X,A)', 'Konst.  Amplitudo (m)   Fase (deg)'
  print '(1X,A)', '------  -------------   ----------'
  do k = 1, nk
     call angka(amp(k), 4, s1)
     call angka(fase(k), 2, s2)
     print '(1X,A3,5X,A13,3X,A10)', nama(k), s1(1:13), s2(1:10)
  end do
  print *
  call angka(formzahl, 4, s1)
  print '(1X,A)', 'Formzahl F   : '//trim(s1)
  if (formzahl <= 0.25d0) then
     print *, 'Tipe pasut   : Semidiurnal (harian ganda)'
  else if (formzahl <= 1.5d0) then
     print *, 'Tipe pasut   : Campuran, dominan semidiurnal'
  else if (formzahl <= 3.0d0) then
     print *, 'Tipe pasut   : Campuran, dominan diurnal'
  else
     print *, 'Tipe pasut   : Diurnal (harian tunggal)'
  end if
  call angka(rmse, 4, s1)
  print '(1X,A)', 'RMSE         : '//trim(s1)//' m'

contains

  integer function hari_julian(d, m, y)
    integer, intent(in) :: d, m, y
    integer :: a, yy, mm
    a = (14 - m) / 12
    yy = y + 4800 - a
    mm = m + 12*a - 3
    hari_julian = d + (153*mm + 2)/5 + 365*yy + yy/4 - yy/100 + yy/400 - 32045
  end function hari_julian

  ! Ubah angka jadi teks dengan d desimal, nol di depan dipaksa muncul
  subroutine angka(v, d, s)
    real(dp), intent(in) :: v
    integer, intent(in) :: d
    character(len=*), intent(out) :: s
    character(len=20) :: fm
    integer :: p

    write(fm,'(A,I1,A)') '(F12.', d, ')'
    write(s,fm) v
    p = index(s, '.')
    if (p > 1) then
       if (s(p-1:p-1) == ' ') then
          s(p-1:p-1) = '0'
       else if (s(p-1:p-1) == '-' .and. p > 2) then
          s(p-2:p-1) = '-0'
       end if
    end if
    s = adjustl(s)
  end subroutine angka

  subroutine gauss(m, a, b, sol)
    integer, intent(in) :: m
    real(dp), intent(inout) :: a(m,m), b(m)
    real(dp), intent(out) :: sol(m)
    integer :: i, k, p
    real(dp) :: faktor, tmp, rowtmp(m)

    do k = 1, m-1
       p = k
       do i = k+1, m
          if (abs(a(i,k)) > abs(a(p,k))) p = i
       end do
       if (p /= k) then
          rowtmp = a(k,:);  a(k,:) = a(p,:);  a(p,:) = rowtmp
          tmp = b(k);       b(k) = b(p);      b(p) = tmp
       end if
       do i = k+1, m
          faktor = a(i,k) / a(k,k)
          a(i,k:m) = a(i,k:m) - faktor * a(k,k:m)
          b(i) = b(i) - faktor * b(k)
       end do
    end do
    do i = m, 1, -1
       sol(i) = (b(i) - sum(a(i,i+1:m) * sol(i+1:m))) / a(i,i)
    end do
  end subroutine gauss

end program analisis_harmonik_pasut