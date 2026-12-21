      real function otimer(tminus)
C
C...	MCLOCK is an integer function that returns 10 ms ticks seconds.
C
      real*4 time_minus, tnow
      integer i_tnow
C
      i_tnow = mclock()
      tnow = float(i_tnow) / 100.E0
      otimer = tnow - tminus
C
      return
      end
