c
      subroutine randmze(iseed)
c
      implicit none
c
      integer*8 iseed, m
      parameter (m = 2147483647)
c
      if (iseed .le. 0) then
         write(6,*) 'The initial seed must be >= 1.'
      end if
      if (iseed .gt. (m-1)) then
         write(6,*) 'The initial seed must be <= m-1.'
      end if
c
      return
      end
