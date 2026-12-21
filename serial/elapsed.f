      INTEGER*8 FUNCTION ELAPSED(t1,t2)
c
c     To compute the elapsed time in milliseconds on the IBM-SP2.
c
      implicit none
      integer*2 i
      integer*4 t(8),t1(8),t2(8),f(4)
c
      f(1)=60*60*1000
      f(2)=60*1000
      f(3)=1000
      f(4)=1
c
      do i=1,8
         t(i)=t2(i)-t1(i)
      end do
c
      ELAPSED=f(1)*t(5)+f(2)*t(6)+f(3)*t(7)+f(4)*t(8)
c
      return
      end

