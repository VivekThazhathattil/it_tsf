# cp_q099 report (batch q099, Q1998..Q2022)
DUP Q1998 -> ch26:vonkarman
DUP Q1999 -> ch26:more-laminar-turbulent-plate (also ch11:more-bl)
WROTE Q2000 -> ch11:cp-q2000
DUP Q2001 -> ch11:more-bl
DUP Q2002 -> ch26:more-laminar-turbulent-plate (Cf ~ Re^-1/5 from 1/7 profile; limitations only a minor extra)
DUP Q2003 -> ch26:vonkarman (also ch30:iq-4)
DUP Q2004 -> ch26:more-laminar-turbulent-plate (also ch11:more-bl)
DUP Q2005 -> ch30:iq-4
DUP Q2006 -> ch30:more6-cf (also ch30:cf)
WROTE Q2007 -> ch11:cp-q2007
DUP Q2008 -> ch26:more-pipe-friction-law
DUP Q2009 -> ch26:moody
DUP Q2010 -> ch11:more-rough (also ch30:rough)
DUP Q2011 -> ch26:moody (Colebrook limits)
DUP Q2012 -> ch26:more-pipe-friction-law
WROTE Q2013 -> ch11:cp-q2013
DUP Q2014 -> ch26:moody
WROTE Q2015 -> ch11:cp-q2015
WROTE Q2016 -> ch11:cp-q2016
WROTE Q2017 -> ch11:cp-q2017
DUP Q2018 -> ch30:quadrant (also ch30:streaks)
DUP Q2019 -> ch11:more-liftup (also ch30:more4-liftup)
DUP Q2020 -> ch11:jq-4
DUP Q2021 -> ch30:ssp
DUP Q2022 -> ch30:hairpin
Corrections/caveats: source Q2001 coefficient 0.381 vs 0.37 not used (dup). Source Q2007 "DNS cost ~ Re^(9/4)" stated as "at least" (wall-bounded DNS is steeper). Q2016: 0.3164 is an empirical fit, so "derive" was rewritten as consistency with the 1/7 profile; derived wall-stress coefficient 0.0233 (textbook 0.0225). Constants B_FR=8.5 (Nikuradse), Spalding/Coles parameters kappa=0.41, B=5, Pi=0.55 are standard values quoted from memory. All numbers verified in notes/onenote/cp_q099_verify.py.
