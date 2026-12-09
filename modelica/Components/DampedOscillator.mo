within PhysSim;
package Components "Acausal Physical Components"
  extends Modelica.Icons.Package;

  model DampedOscillator "1D Mass-Spring-Damper with Viscous Heat Dissipation"
    import SI = Modelica.Units.SI;
    parameter SI.Mass m = 1.0 "Mass";
    parameter SI.TranslationalSpringConstant k = 25.0 "Spring stiffness";
    parameter SI.TranslationalDampingConstant c = 0.5 "Viscous damping";
    parameter SI.Position x0 = 1.0 "Initial displacement";
    parameter SI.Velocity v0 = 0.0 "Initial velocity";

    SI.Position x(start=x0, fixed=true) "Displacement";
    SI.Velocity v(start=v0, fixed=true) "Velocity";
    SI.Power Q_diss "Viscous dissipation power";
  equation
    v = der(x);
    m * der(v) + c * v + k * x = 0;
    Q_diss = c * v * v;
  end DampedOscillator;

end Components;
