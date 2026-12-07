model ThermalRC "Masse thermique chauffee, pertes vers l'ambiance"
  parameter Real C = 500 "Capacite thermique (J/K)";
  parameter Real R = 0.2 "Resistance thermique vers l'ambiance (K/W)";
  parameter Real P = 50 "Puissance dissipee (W)";
  parameter Real Ta = 293.15 "Temperature ambiante (K)";
  Real T(start = 293.15, fixed = true) "Temperature de la masse (K)";
equation
  C * der(T) = P - (T - Ta) / R;
end ThermalRC;
