
(function(){
  "use strict";

  var AW = {H:1.008,He:4.0026,Li:6.94,Be:9.0122,B:10.81,C:12.011,N:14.007,O:15.999,F:18.998,Ne:20.18,
  Na:22.99,Mg:24.305,Al:26.982,Si:28.085,P:30.974,S:32.06,Cl:35.45,Ar:39.948,K:39.098,Ca:40.078,
  Sc:44.956,Ti:47.867,V:50.942,Cr:51.996,Mn:54.938,Fe:55.845,Co:58.933,Ni:58.693,Cu:63.546,Zn:65.38,
  Ga:69.723,Ge:72.63,As:74.922,Se:78.971,Br:79.904,Kr:83.798,Rb:85.468,Sr:87.62,Y:88.906,Zr:91.224,
  Nb:92.906,Mo:95.95,Tc:98,Ru:101.07,Rh:102.91,Pd:106.42,Ag:107.87,Cd:112.41,In:114.82,Sn:118.71,
  Sb:121.76,Te:127.6,I:126.9,Xe:131.29,Cs:132.91,Ba:137.33,La:138.91,Ce:140.12,Pr:140.91,Nd:144.24,
  Pm:145,Sm:150.36,Eu:151.96,Gd:157.25,Tb:158.93,Dy:162.5,Ho:164.93,Er:167.26,Tm:168.93,Yb:173.05,
  Lu:174.97,Hf:178.49,Ta:180.95,W:183.84,Re:186.21,Os:190.23,Ir:192.22,Pt:195.08,Au:196.97,Hg:200.59,
  Tl:204.38,Pb:207.2,Bi:208.98,Po:209,At:210,Rn:222,Fr:223,Ra:226,Ac:227,Th:232.04,Pa:231.04,U:238.03,Np:237,Pu:244,Am:243,Cm:247,Bk:247,Cf:251,Es:252,Fm:257,Md:258,No:259,Lr:266,Rf:267,Db:268,Sg:269,Bh:270,Hs:277,Mt:278,Ds:281,Rg:282,Cn:285,Nh:286,Fl:289,Mc:290,Lv:293,Ts:294,Og:294};

  var NA = 6.02214076e23;

  function $(id){ return document.getElementById(id) || document.createElement("div"); }
  function num(x, digits){
    if(!isFinite(x)) return "-";
    var v = Number(x.toPrecision(digits || 6));
    if(v !== 0 && Math.abs(v) < 1e-4) return v.toExponential();
    return v.toLocaleString("en-US",{maximumFractionDigits:6});
  }
  function val(id){ return parseFloat($(id).value); }
  function say(outId, noteId, text, unitId, unitText){
    $(outId).textContent = text;
    if(unitId) $(unitId).textContent = unitText || "";
    var n = $(noteId);
    n.className = "note";
    return n;
  }
  function fail(outId, noteId, msg, unitId){
    $(outId).textContent = "-";
    if(unitId) $(unitId).textContent = "";
    var n = $(noteId);
    n.className = "note err";
    n.textContent = msg;
  }

  /* ---------- formula parser ---------- */
  // Strict parser: rejects unmatched delimiters, empty groups, zero counts,
  // malformed decimals and silently ignored characters.
  function parseGroup(s){
    var i = 0;
    function readNumber(){
      var rest = s.slice(i), m = rest.match(/^(?:\d+(?:\.\d+)?|\.\d+)/);
      if(!m) return null;
      i += m[0].length;
      var value = Number(m[0]);
      if(!isFinite(value) || value <= 0) throw new Error("Atom counts and multipliers must be greater than zero.");
      return value;
    }
    function sequence(nested){
      var counts = {}, found = false;
      while(i < s.length){
        var c = s.charAt(i);
        if(c === ")"){
          if(!nested) throw new Error("Unexpected closing parenthesis.");
          i++;
          if(!found) throw new Error("Empty parentheses are not a chemical formula.");
          return counts;
        }
        if(c === "("){
          i++;
          var inner = sequence(true);
          var groupMultiplier = readNumber();
          if(groupMultiplier === null) groupMultiplier = 1;
          for(var key in inner) counts[key] = (counts[key] || 0) + inner[key] * groupMultiplier;
          found = true;
        } else if(c >= "A" && c <= "Z"){
          var symbol = c; i++;
          while(i < s.length && s.charAt(i) >= "a" && s.charAt(i) <= "z") symbol += s.charAt(i++);
          var atomCount = readNumber();
          counts[symbol] = (counts[symbol] || 0) + (atomCount === null ? 1 : atomCount);
          found = true;
        } else {
          throw new Error("Unexpected character: " + c);
        }
      }
      if(nested) throw new Error("A closing parenthesis is missing.");
      if(!found) throw new Error("No elements found in that formula.");
      return counts;
    }
    var result = sequence(false);
    if(i !== s.length) throw new Error("The formula contains unused characters.");
    return result;
  }

  function formulaCounts(formula){
    var s = String(formula || "").replace(/\s+/g,"")
      .replace(/[⋅∙*]/g,"·")
      .replace(/\[/g,"(").replace(/\]/g,")")
      .replace(/\{/g,"(").replace(/\}/g,")");
    if(!s) throw new Error("Type a formula first.");
    var parts = s.split("·"), total = {};
    if(parts.some(function(part){ return !part; })) throw new Error("A hydrate dot must have a formula on both sides.");
    for(var p = 0; p < parts.length; p++){
      var part = parts[p], multiplier = 1;
      var match = part.match(/^(\d+(?:\.\d+)?)(?=[A-Z(])/);
      if(match){
        multiplier = Number(match[1]);
        if(!isFinite(multiplier) || multiplier <= 0) throw new Error("Formula multipliers must be greater than zero.");
        part = part.slice(match[1].length);
      }
      var counts = parseGroup(part);
      for(var key in counts) total[key] = (total[key] || 0) + counts[key] * multiplier;
    }
    var unknown = Object.keys(total).filter(function(symbol){ return !(symbol in AW); });
    if(unknown.length) throw new Error("Unknown element: " + unknown.join(", "));
    return total;
  }

  function molarMass(formula){
    var total = formulaCounts(formula);
    var mass = 0, rows = [], unknown = [];
    for(var el in total){
      if(!(el in AW)){ unknown.push(el); continue; }
      var contribution = AW[el] * total[el];
      mass += contribution;
      rows.push({el: el, n: total[el], mass: contribution});
    }
    if(unknown.length) throw new Error("Unknown element: " + unknown.join(", "));
    if(!rows.length || !isFinite(mass) || mass <= 0) throw new Error("No valid elements found in that formula.");
    rows.sort(function(a,b){ return b.mass - a.mass; });
    return {mass: mass, rows: rows};
  }

  /* ---------- 1. molar mass ---------- */
  function runMolarMass(){
    var input = $("mm-formula"), table = $("mm-table");
    try{
      var r = molarMass(input.value);
      $("mm-value").textContent = num(r.mass, 7);
      var tbody = table.querySelector("tbody");
      tbody.innerHTML = "";
      for(var i = 0; i < r.rows.length; i++){
        var row = r.rows[i];
        var tr = document.createElement("tr");
        tr.innerHTML = "<td>" + row.el + "</td><td class='n'>" + num(row.n, 6) +
          "</td><td class='n'>" + num(row.mass, 6) + "</td><td class='n'>" +
          ((row.mass / r.mass) * 100).toFixed(2) + "</td>";
        tbody.appendChild(tr);
      }
      table.hidden = false;
      var n = $("mm-note");
      n.className = "note";
      n.textContent = "Molar mass of " + input.value.trim() + ".";
    } catch(err){
      $("mm-value").textContent = "-";
      table.hidden = true;
      fail("mm-value", "mm-note", err.message);
    }
  }
  $("mm-form").addEventListener("submit", function(e){ e.preventDefault(); runMolarMass(); });
  var chips = document.querySelectorAll(".chips button");
  for(var ci = 0; ci < chips.length; ci++){
    chips[ci].addEventListener("click", function(){
      $("mm-formula").value = this.getAttribute("data-fill");
      runMolarMass();
    });
  }

  /* ---------- 2. dilution ---------- */
  $("dil-form").addEventListener("submit", function(e){
    e.preventDefault();
    var c1 = val("dil-c1"), v1 = val("dil-v1"), v2 = val("dil-v2");
    if(!isFinite(c1) || !isFinite(v1) || !isFinite(v2) || c1 < 0 || v1 <= 0 || v2 <= 0 || v2 < v1){
      fail("dil-value", "dil-note", "Use a non-negative stock concentration, a positive stock volume, and a final volume no smaller than the stock volume.");
      return;
    }
    var c2 = c1 * v1 / v2;
    var n = say("dil-value", "dil-note", num(c2, 6));
    n.textContent = "Dilution factor " + num(v2 / v1, 4) + "x. You add about " +
      num(v2 - v1, 6) + " mL of solvent to " + num(v1, 6) + " mL of stock.";
  });

  /* ---------- 3. molarity ---------- */
  $("mol-form").addEventListener("submit", function(e){
    e.preventDefault();
    var mass = val("mol-mass"), vol = val("mol-vol"), mw = val("mol-mw");
    if(!isFinite(mw) || mw <= 0){
      try{ mw = molarMass($("mol-formula").value).mass; }
      catch(err){ fail("mol-value", "mol-note", "Give a valid formula or a molar mass."); return; }
    }
    if(!isFinite(mass) || !isFinite(vol) || mass < 0 || vol <= 0){
      fail("mol-value", "mol-note", "Mass must be non-negative and solution volume must be above zero.");
      return;
    }
    var moles = mass / mw;
    var n = say("mol-value", "mol-note", num(moles / (vol / 1000), 6));
    n.textContent = num(moles, 6) + " mol in " + num(vol, 6) + " mL, using " +
      num(mw, 6) + " g/mol. That is " + num(moles * 1000, 6) + " mmol.";
  });

  /* ---------- 4. pH ---------- */
  function togglePhKa(){
    var mode = $("ph-mode").value;
    $("ph-ka-wrap").hidden = !(mode === "wa" || mode === "wb");
  }
  $("ph-mode").addEventListener("change", togglePhKa);

  $("ph-form").addEventListener("submit", function(e){
    e.preventDefault();
    var mode = $("ph-mode").value, c = val("ph-c");
    if(!isFinite(c) || c <= 0){
      fail("ph-value", "ph-note", "Concentration must be a number above zero.");
      return;
    }

    var h, oh, extra = "";
    var weak = (mode === "wa" || mode === "wb");

    if(mode === "h"){ h = c; }
    else if(mode === "sa1"){ h = (c + Math.sqrt(c*c + 4e-14)) / 2; }
    else if(mode === "sa2"){ h = (2*c + Math.sqrt(4*c*c + 4e-14)) / 2; }
    else if(mode === "sb1"){ oh = (c + Math.sqrt(c*c + 4e-14)) / 2; }
    else if(mode === "sb2"){ oh = (2*c + Math.sqrt(4*c*c + 4e-14)) / 2; }
    else {
      var k = val("ph-ka");
      if(!isFinite(k) || k <= 0){
        fail("ph-value", "ph-note", "Enter a Ka or Kb above zero.");
        return;
      }
      var x = (2 * k * c) / (k + Math.sqrt(k * k + 4 * k * c));
      if(mode === "wa"){ h = x; } else { oh = x; }

      var alpha = (x / c) * 100;
      extra = "Degree of dissociation " + num(alpha, 4) + "%. This quadratic estimate neglects water autoionization; very dilute solutions may need a fuller equilibrium calculation.";
    }

    var pH = (h !== undefined) ? -Math.log10(h) : 14 + Math.log10(oh);
    var pOH = 14 - pH;
    var n = say("ph-value", "ph-note", pH.toFixed(2));

    var base = "pOH " + pOH.toFixed(2) + ", [H+] " +
      num(h !== undefined ? h : Math.pow(10, -pH), 4) + " M, [OH-] " +
      num(oh !== undefined ? oh : Math.pow(10, -pOH), 4) + " M. Assumes 25 C" +
      (weak ? "." : " and complete dissociation.");

    n.textContent = base + (extra ? " " + extra : "");
  });

  togglePhKa();

  /* ---------- 5. buffer ---------- */
  $("buf-form").addEventListener("submit", function(e){
    e.preventDefault();
    var pka = val("buf-pka"), a = val("buf-a"), ha = val("buf-ha");
    if(!isFinite(pka) || !isFinite(a) || !isFinite(ha) || a <= 0 || ha <= 0){
      fail("buf-value", "buf-note", "Both concentrations must be above zero, and pKa must be a number.");
      return;
    }
    var ratio = a / ha;
    var pH = pka + Math.log10(ratio);
    var n = say("buf-value", "buf-note", pH.toFixed(2));
    var msg = "Ratio [A-]/[HA] is " + num(ratio, 4) + ". ";
    if(ratio < 0.1 || ratio > 10){
      msg += "That is outside the useful buffering range, where the ratio should stay between 0.1 and 10.";
    } else {
      msg += "That is inside the useful buffering range.";
    }
    n.textContent = msg;
  });

  /* ---------- 6. ideal gas ---------- */
  $("gas-form").addEventListener("submit", function(e){
    e.preventDefault();
    var R = 0.0820574;
    var ids = ["gas-p","gas-v","gas-n","gas-t"];
    var vals = ids.map(function(id){
      var raw = $(id).value.trim();
      return raw === "" ? null : parseFloat(raw);
    });
    var blanks = [];
    for(var i = 0; i < 4; i++){ if(vals[i] === null || !isFinite(vals[i])) blanks.push(i); }
    if(blanks.length !== 1){
      fail("gas-value", "gas-note", "Leave exactly one field empty, the one you want solved.", "gas-unit");
      return;
    }
    var P = vals[0], V = vals[1], nn = vals[2], T = vals[3];
    var K = (T === null) ? null : T + 273.15;
    var target = blanks[0], result, label;
    if(target === 0){
      if(V <= 0 || nn <= 0 || K <= 0){ fail("gas-value","gas-note","Volume, amount and temperature must be above zero.","gas-unit"); return; }
      result = nn * R * K / V; label = "atm";
    } else if(target === 1){
      if(P <= 0 || nn <= 0 || K <= 0){ fail("gas-value","gas-note","Pressure, amount and temperature must be above zero.","gas-unit"); return; }
      result = nn * R * K / P; label = "L";
    } else if(target === 2){
      if(P <= 0 || V <= 0 || K <= 0){ fail("gas-value","gas-note","Pressure, volume and temperature must be above zero.","gas-unit"); return; }
      result = P * V / (R * K); label = "mol";
    } else {
      if(P <= 0 || V <= 0 || nn <= 0){ fail("gas-value","gas-note","Pressure, volume and amount must be above zero.","gas-unit"); return; }
      result = P * V / (nn * R); label = "K";
    }
    var n = say("gas-value", "gas-note", num(result, 6), "gas-unit", label);
    n.textContent = (target === 3)
      ? "That is " + num(result - 273.15, 6) + " C. R = 0.0820574 L atm / (mol K)."
      : "R = 0.0820574 L atm / (mol K), temperature " + num(K, 6) + " K.";
  });

  /* ---------- 7. Beer-Lambert ---------- */
  $("beer-form").addEventListener("submit", function(e){
    e.preventDefault();
    var ids = ["beer-a","beer-e","beer-b","beer-c"];
    var vals = ids.map(function(id){
      var raw = $(id).value.trim();
      return raw === "" ? null : parseFloat(raw);
    });
    var blanks = [];
    for(var i = 0; i < 4; i++){ if(vals[i] === null || !isFinite(vals[i])) blanks.push(i); }
    if(blanks.length !== 1){
      fail("beer-value", "beer-note", "Leave exactly one field empty, the one you want solved.", "beer-unit");
      return;
    }
    var A = vals[0], eps = vals[1], b = vals[2], c = vals[3];
    var target = blanks[0], result, label, msg;
    if(target === 0){
      if(eps <= 0 || b <= 0 || c <= 0){ fail("beer-value","beer-note","Absorptivity, path length and concentration must be above zero.","beer-unit"); return; }
      result = eps * b * c; label = "absorbance";
      msg = "A = " + num(eps, 6) + " x " + num(b, 6) + " x " + num(c, 6) + ".";
    } else if(target === 1){
      if(A <= 0 || b <= 0 || c <= 0){ fail("beer-value","beer-note","Absorbance, path length and concentration must be above zero.","beer-unit"); return; }
      result = A / (b * c); label = "L mol-1 cm-1";
      msg = "Molar absorptivity from A / (b c).";
    } else if(target === 2){
      if(A <= 0 || eps <= 0 || c <= 0){ fail("beer-value","beer-note","Absorbance, absorptivity and concentration must be above zero.","beer-unit"); return; }
      result = A / (eps * c); label = "cm";
      msg = "Path length from A / (e c).";
    } else {
      if(A <= 0 || eps <= 0 || b <= 0){ fail("beer-value","beer-note","Absorbance, absorptivity and path length must be above zero.","beer-unit"); return; }
      result = A / (eps * b); label = "mol/L";
      msg = "Concentration from A / (e b).";
    }
    var n = say("beer-value", "beer-note", num(result, 6), "beer-unit", label);
    if(target === 0 && result > 1){
      msg += " Above about A = 1 the response usually stops being linear, so dilute and measure again.";
    }
    n.textContent = msg;
  });

  /* ---------- 8. half-life ---------- */
  $("hl-form").addEventListener("submit", function(e){
    e.preventDefault();
    var ids = ["hl-n0", "hl-t", "hl-time", "hl-n"];
    var values = ids.map(function(id){
      var raw = $(id).value.trim();
      return raw === "" ? null : Number(raw);
    });
    var blanks = [];
    for(var i = 0; i < values.length; i++){
      if(values[i] === null || !isFinite(values[i])) blanks.push(i);
    }
    if(blanks.length !== 1){
      fail("hl-value", "hl-note", "Fill in exactly three fields and leave the quantity you want to calculate empty.");
      return;
    }
    var target = blanks[0], n0 = values[0], halfLife = values[1], elapsed = values[2], remaining = values[3];
    var result, label;
    if(target === 3){
      if(n0 < 0 || halfLife <= 0 || elapsed < 0){ fail("hl-value", "hl-note", "Starting amount and elapsed time cannot be negative; half-life must be above zero."); return; }
      result = n0 * Math.pow(0.5, elapsed / halfLife); label = "remaining amount";
    } else if(target === 0){
      if(remaining < 0 || halfLife <= 0 || elapsed < 0){ fail("hl-value", "hl-note", "Remaining amount and elapsed time cannot be negative; half-life must be above zero."); return; }
      result = remaining * Math.pow(2, elapsed / halfLife); label = "starting amount";
    } else if(target === 1){
      if(n0 <= 0 || remaining <= 0 || remaining >= n0 || elapsed <= 0){ fail("hl-value", "hl-note", "To calculate half-life, use a positive starting amount, a smaller positive remaining amount, and positive elapsed time."); return; }
      result = -elapsed / (Math.log(remaining / n0) / Math.LN2); label = "half-life";
    } else {
      if(n0 <= 0 || remaining <= 0 || remaining > n0 || halfLife <= 0){ fail("hl-value", "hl-note", "To calculate elapsed time, use a positive starting amount, a smaller or equal positive remaining amount, and a positive half-life."); return; }
      result = halfLife * (Math.log(n0 / remaining) / Math.LN2); label = "elapsed time";
    }
    if(!isFinite(result) || result < 0){ fail("hl-value", "hl-note", "These values do not produce a finite, physically meaningful result."); return; }
    $("hl-value").textContent = num(result, 7);
    $("hl-unit").textContent = label;
    var n = $("hl-note"); n.className = "note";
    if(target === 3 || target === 0){
      var n0f = target === 0 ? result : n0, remf = target === 3 ? result : remaining;
      var percent = n0f > 0 ? (remf / n0f) * 100 : 0;
      n.textContent = num(elapsed / halfLife, 5) + " half-lives have elapsed; " + num(percent, 5) + "% of the starting amount remains.";
    } else {
      n.textContent = "The result uses first-order decay: N = N0 x (1/2)^(t / t1/2). Amounts must share one unit, and both time values must share one unit.";
    }
  });

  /* ---------- 9. percent yield ---------- */
  $("yield-form").addEventListener("submit", function(e){
    e.preventDefault();
    var actual = val("y-actual"), theo = val("y-theo");
    if(!isFinite(actual) || !isFinite(theo) || theo <= 0 || actual < 0){
      fail("yield-value", "yield-note", "The theoretical yield must be above zero.");
      return;
    }
    var pct = (actual / theo) * 100;
    var n = say("yield-value", "yield-note", pct.toFixed(2));
    var msg = "You recovered " + num(actual, 6) + " g of a possible " + num(theo, 6) + " g.";
    if(pct > 100){
      msg += " Above 100% usually means the product is still wet or contains an impurity.";
    } else if(pct < 60){
      msg += " A low yield is worth explaining in the discussion: losses in transfer, an incomplete reaction or a side reaction.";
    }
    n.textContent = msg;
  });

  /* ---------- 10. Gibbs ---------- */
  $("gibbs-form").addEventListener("submit", function(e){
    e.preventDefault();
    var dh = val("g-h"), ds = val("g-s"), tc = val("g-t");
    if(!isFinite(dh) || !isFinite(ds) || !isFinite(tc) || tc < -273.15){
      fail("gibbs-value", "gibbs-note", "Enter numeric values and a temperature at or above absolute zero.");
      return;
    }
    var K = tc + 273.15;
    var dg = dh - (K * ds) / 1000;
    var n = say("gibbs-value", "gibbs-note", num(dg, 6));
    var msg = "At " + num(K, 6) + " K the T dS term is " + num((K * ds) / 1000, 6) + " kJ/mol. ";
    msg += (Math.abs(dg) < 1e-9) ? "ΔG is approximately zero: the system is at equilibrium."
         : (dg < 0) ? "ΔG is negative, so the reaction is spontaneous in the forward direction."
                    : "ΔG is positive, so the forward reaction is not spontaneous.";
    n.textContent = msg;
  });

  /* ---------- 11. moles and particles ---------- */
  $("moles-form").addEventListener("submit", function(e){
    e.preventDefault();
    var mass = val("mp-mass"), mw = val("mp-mw");
    if(!isFinite(mw) || mw <= 0){
      try{ mw = molarMass($("mp-formula").value).mass; }
      catch(err){ fail("mp-value", "mp-note", "Give a valid formula or a molar mass."); return; }
    }
    if(!isFinite(mass) || mass < 0){
      fail("mp-value", "mp-note", "Mass must be a number.");
      return;
    }
    var moles = mass / mw;
    var n = say("mp-value", "mp-note", num(moles, 6));
    n.textContent = num(moles * 1000, 6) + " mmol, using " + num(mw, 6) + " g/mol. That is " +
      num(moles * NA, 4) + " particles, or " + num(moles * 22.414, 4) + " L of ideal gas at 0 C and 1 atm.";
  });

  /* ---------- 12. unit converter ---------- */
  var UNITS = {
    pressure: {u: {Pa:1, kPa:1000, bar:100000, atm:101325, mmHg:133.322, psi:6894.76}},
    volume: {u: {L:1, mL:0.001, cm3:0.001, m3:1000, "gal (US)":3.78541, "fl oz (US)":0.0295735}},
    energy: {u: {J:1, kJ:1000, cal:4.184, kcal:4184, kWh:3600000, eV:1.602176634e-19}},
    temperature: {u: {"C":1, "F":1, "K":1}}
  };

  function fillUnits(){ if(!document.getElementById("conv-cat"))return;
    var cat = $("conv-cat").value;
    var keys = Object.keys(UNITS[cat].u);
    var from = $("conv-from"), to = $("conv-to");
    from.innerHTML = ""; to.innerHTML = "";
    keys.forEach(function(k, i){
      var o1 = document.createElement("option");
      o1.value = k; o1.textContent = k;
      from.appendChild(o1);
      var o2 = document.createElement("option");
      o2.value = k; o2.textContent = k;
      to.appendChild(o2);
      if(i === 1) to.value = k;
    });
    from.value = keys[0];
    to.value = keys[Math.min(1, keys.length - 1)];
  }

  function toKelvin(v, unit){
    if(unit === "C") return v + 273.15;
    if(unit === "F") return (v - 32) * 5 / 9 + 273.15;
    return v;
  }
  function fromKelvin(k, unit){
    if(unit === "C") return k - 273.15;
    if(unit === "F") return (k - 273.15) * 9 / 5 + 32;
    return k;
  }

  $("conv-cat").addEventListener("change", fillUnits);

  $("conv-swap").addEventListener("click", function(){
    var from = $("conv-from"), to = $("conv-to");
    var tmp = from.value;
    from.value = to.value;
    to.value = tmp;
    $("conv-form").dispatchEvent(new Event("submit"));
  });

  $("conv-form").addEventListener("submit", function(e){
    e.preventDefault();
    var cat = $("conv-cat").value;
    var v = val("conv-val");
    var from = $("conv-from").value, to = $("conv-to").value;
    if(!isFinite(v)){
      fail("conv-value", "conv-note", "Type a number to convert.", "conv-unit");
      return;
    }
    var result;
    if(cat === "temperature"){
      var kelvin = toKelvin(v, from);
      if(kelvin < 0){ fail("conv-value", "conv-note", "Temperature cannot be below absolute zero.", "conv-unit"); return; }
      result = fromKelvin(kelvin, to);
    } else {
      var table = UNITS[cat].u;
      result = v * table[from] / table[to];
    }
    var n = say("conv-value", "conv-note", num(result, 8), "conv-unit", to);
    n.textContent = num(v, 8) + " " + from + " equals " + num(result, 8) + " " + to + ".";
  });

  /* ---------- 13. limiting reagent ---------- */
  function parseSide(side){
    var terms = side.split("+"), out = [];
    for(var i = 0; i < terms.length; i++){
      var t = terms[i].trim();
      if(!t) throw new Error("Remove empty terms around the plus signs.");
      var m = t.match(/^(\d+(?:\.\d+)?)\s*(.+)$/);
      var coef = 1, formula = t;
      if(m){ coef = Number(m[1]); formula = m[2]; }
      if(!isFinite(coef) || coef <= 0 || !formula) throw new Error("Every stoichiometric coefficient must be greater than zero.");
      formula = formula.replace(/\s+/g,"");
      formulaCounts(formula);
      out.push({coef: coef, formula: formula});
    }
    return out;
  }

  function requireBalancedEquation(left, right){
    function totals(species){
      var result = {};
      species.forEach(function(item){
        var counts = formulaCounts(item.formula);
        Object.keys(counts).forEach(function(element){
          result[element] = (result[element] || 0) + counts[element] * item.coef;
        });
      });
      return result;
    }
    var l = totals(left), r = totals(right);
    var elements = {};
    Object.keys(l).concat(Object.keys(r)).forEach(function(element){ elements[element] = true; });
    var mismatches = Object.keys(elements).filter(function(element){
      return Math.abs((l[element] || 0) - (r[element] || 0)) > 1e-8;
    });
    if(mismatches.length) throw new Error("The equation is not balanced for: " + mismatches.join(", ") + ". Balance it before calculating the limiting reagent.");
  }

  function buildLimMasses(){ if(!document.getElementById("lim-eq"))return;
    var box = $("lim-masses");
    var eq = $("lim-eq").value;
    var parts = eq.split(/->|=>|→|=/);
    var left = [];
    if(parts.length === 2){
      try{ left = parseSide(parts[0]); }catch(err){ left = []; }
    }

    var old = {};
    var ins = box.querySelectorAll("input");
    for(var i = 0; i < ins.length; i++){
      old[ins[i].getAttribute("data-formula")] = ins[i].value;
    }

    box.innerHTML = "";
    for(var j = 0; j < left.length; j++){
      var f = left[j].formula;
      var wrap = document.createElement("div");
      var lab = document.createElement("label");
      var id = "lim-m-" + j;
      lab.setAttribute("for", id);
      lab.textContent = "Mass of " + f + " (g)";
      var inp = document.createElement("input");
      inp.id = id;
      inp.type = "number";
      inp.step = "any";
      inp.min = "0";
      inp.setAttribute("data-formula", f);
      inp.value = (f in old) ? old[f] : (j === 0 ? "4" : (j === 1 ? "32" : "1"));
      wrap.appendChild(lab);
      wrap.appendChild(inp);
      box.appendChild(wrap);
    }
  }

  $("lim-eq").addEventListener("input", buildLimMasses);

  $("lim-form").addEventListener("submit", function(e){
    e.preventDefault();
    var eq = $("lim-eq").value;
    var parts = eq.split(/->|=>|→|=/);
    if(parts.length !== 2){
      fail("lim-value", "lim-note", "Write the equation with an arrow, for example 2H2 + O2 -> 2H2O.", "lim-unit");
      $("lim-table").hidden = true;
      $("lim-prod-table").hidden = true;
      return;
    }

    var left, right;
    try{
      left = parseSide(parts[0]);
      right = parseSide(parts[1]);
      if(!left.length) throw new Error("No reactants on the left side.");
      if(!right.length) throw new Error("No product on the right side.");
      requireBalancedEquation(left, right);
    }catch(err){
      fail("lim-value", "lim-note", err.message, "lim-unit");
      $("lim-table").hidden = true;
      $("lim-prod-table").hidden = true;
      return;
    }

    var inputs = $("lim-masses").querySelectorAll("input");
    if(inputs.length !== left.length){
      buildLimMasses();
      inputs = $("lim-masses").querySelectorAll("input");
    }

    var masses = [];
    for(var i = 0; i < left.length; i++){
      var mv = inputs[i] ? parseFloat(inputs[i].value) : NaN;
      if(!isFinite(mv) || mv < 0){
        fail("lim-value", "lim-note", "Give a mass for every reactant.", "lim-unit");
        $("lim-table").hidden = true;
        $("lim-prod-table").hidden = true;
        return;
      }
      masses.push(mv);
    }

    try{
      var rows = [], limiting = null, minRatio = Infinity;

      for(var k = 0; k < left.length; k++){
        var mw = molarMass(left[k].formula).mass;
        var moles = masses[k] / mw;
        var ratio = moles / left[k].coef;
        rows.push({formula: left[k].formula, moles: moles, ratio: ratio, coef: left[k].coef, mw: mw});
        if(ratio < minRatio){ minRatio = ratio; limiting = k; }
      }

      var tbody = $("lim-table").querySelector("tbody");
      tbody.innerHTML = "";
      for(var r = 0; r < rows.length; r++){
        var tr = document.createElement("tr");
        tr.innerHTML = "<td>" + rows[r].formula + "</td><td class='n'>" + num(rows[r].moles, 6) +
          "</td><td class='n'>" + num(rows[r].ratio, 6) + "</td><td>" +
          (r === limiting ? "limiting" : "in excess") + "</td>";
        tbody.appendChild(tr);
      }
      $("lim-table").hidden = false;

      var prodRows = [], prodParts = [];
      for(var p = 0; p < right.length; p++){
        var pmw = molarMass(right[p].formula).mass;
        var pmoles = minRatio * right[p].coef;
        var pmass = pmoles * pmw;
        prodRows.push({formula: right[p].formula, moles: pmoles, mass: pmass});
        prodParts.push(num(pmass, 6) + " g of " + right[p].formula);
      }

      var ptbody = $("lim-prod-table").querySelector("tbody");
      ptbody.innerHTML = "";
      for(var q = 0; q < prodRows.length; q++){
        var ptr = document.createElement("tr");
        ptr.innerHTML = "<td>" + prodRows[q].formula + "</td><td class='n'>" + num(prodRows[q].moles, 6) +
          "</td><td class='n'>" + num(prodRows[q].mass, 6) + "</td>";
        ptbody.appendChild(ptr);
      }
      $("lim-prod-table").hidden = false;

      var excessParts = [];
      for(var x = 0; x < rows.length; x++){
        if(x === limiting) continue;
        var leftOver = (rows[x].moles - minRatio * rows[x].coef) * rows[x].mw;
        if(leftOver > 1e-12) excessParts.push(num(leftOver, 6) + " g of " + rows[x].formula);
      }

      var n = say("lim-value", "lim-note", num(prodRows[0].mass, 6), "lim-unit", "g of " + prodRows[0].formula);
      var msg = "Limiting reagent: " + rows[limiting].formula + ". Products: " + prodParts.join(", ") + ".";
      msg += " Left over: " + (excessParts.length ? excessParts.join(", ") : "none") + ".";
      n.textContent = msg;
    }catch(err){
      fail("lim-value", "lim-note", err.message, "lim-unit");
      $("lim-table").hidden = true;
      $("lim-prod-table").hidden = true;
    }
  });

  buildLimMasses();

  /* ---------- 14. percent composition ---------- */
  $("pc-form").addEventListener("submit", function(e){
    e.preventDefault();
    var table = $("pc-table");
    try{
      var r = molarMass($("pc-formula").value);
      var tbody = table.querySelector("tbody");
      tbody.innerHTML = "";
      for(var i = 0; i < r.rows.length; i++){
        var row = r.rows[i];
        var tr = document.createElement("tr");
        tr.innerHTML = "<td>" + row.el + "</td><td class='n'>" + num(row.n, 6) +
          "</td><td class='n'>" + num(row.mass, 6) + "</td><td class='n'>" +
          ((row.mass / r.mass) * 100).toFixed(2) + "</td>";
        tbody.appendChild(tr);
      }
      table.hidden = false;
      var n = $("pc-note");
      n.className = "note";
      n.textContent = "Molar mass " + num(r.mass, 7) + " g/mol. Percentages add up to 100%.";
    } catch(err){
      table.hidden = true;
      var n2 = $("pc-note");
      n2.className = "note err";
      n2.textContent = err.message;
    }
  });

  /* ---------- 15. empirical formula ---------- */
  $("emp-form").addEventListener("submit", function(e){
    e.preventDefault();
    var lines = $("emp-input").value.split(/\n+/);
    var items = [];
    for(var i = 0; i < lines.length; i++){
      var line = lines[i].trim();
      if(!line) continue;
      var m = line.match(/^([A-Za-z]{1,2})\s*[:\s]\s*(\d+(?:\.\d+)?)$/);
      if(!m){ fail("emp-value", "emp-note", "Each line should be an element and a mass, like O 53.3."); return; }
      var el = m[1].charAt(0).toUpperCase() + m[1].slice(1).toLowerCase();
      if(!(el in AW)){ fail("emp-value", "emp-note", "Unknown element: " + el); return; }
      items.push({el: el, mass: parseFloat(m[2])});
    }
    if(items.length < 2){ fail("emp-value", "emp-note", "Give at least two elements."); return; }
    var moles = items.map(function(it){ return it.mass / AW[it.el]; });
    var min = Math.min.apply(null, moles);
    if(min <= 0){ fail("emp-value", "emp-note", "Every mass must be above zero."); return; }
    var ratios = moles.map(function(v){ return v / min; });
    var best = null;
    for(var k = 1; k <= 6; k++){
      var scaled = ratios.map(function(v){ return v * k; });
      var ok = scaled.every(function(v){ return Math.abs(v - Math.round(v)) < 0.05; });
      if(ok){ best = scaled.map(Math.round); break; }
    }
    if(!best){ fail("emp-value", "emp-note", "The ratios do not come out as small whole numbers. Check the masses."); return; }
    var formula = "";
    for(var j = 0; j < items.length; j++){
      formula += items[j].el + (best[j] > 1 ? best[j] : "");
    }
    var n = say("emp-value", "emp-note", formula);
    n.textContent = "Mole ratios: " + ratios.map(function(v){ return num(v, 4); }).join(" : ") +
      ". Molar mass of the empirical formula: " + num(molarMass(formula).mass, 6) + " g/mol.";
  });

  /* ---------- 16. titration ---------- */
  $("tit-form").addEventListener("submit", function(e){
    e.preventDefault();
    var ca = val("tit-ca"), va = val("tit-va"), vb = val("tit-vb");
    if(!isFinite(ca) || !isFinite(va) || !isFinite(vb) || va <= 0 || vb <= 0 || ca < 0){
      fail("tit-value", "tit-note", "Volumes must be above zero and the concentration a number.");
      return;
    }
    var nr = val("tit-n"); if(!isFinite(nr) || nr <= 0) nr = 1;
    var cb = nr * ca * va / vb;
    var n = say("tit-value", "tit-note", num(cb, 6));
    n.textContent = nr !== 1 ? "C2 V2 = n C1 V1, with n the mole ratio you entered." : "C1 V1 = C2 V2 with a 1:1 reaction. " + num(ca * va, 6) + " mmol of acid or base were neutralised.";
  });

  /* ---------- 17. Antoine ---------- */
  var ANT = {water:[8.07131,1730.63,233.426],ethanol:[8.20417,1642.89,230.3],benzene:[6.90565,1211.033,220.79],acetone:[7.11714,1210.595,229.664],methanol:[8.08097,1582.271,239.726]};
  $("ant-sub").addEventListener("change", function(){
    var p = ANT[this.value];
    if(p){ $("ant-a").value = p[0]; $("ant-b").value = p[1]; $("ant-c").value = p[2]; }
  });
  $("ant-form").addEventListener("submit", function(e){
    e.preventDefault();
    var A = val("ant-a"), B = val("ant-b"), C = val("ant-c"), T = val("ant-t");
    if(![A,B,C,T].every(isFinite) || C + T === 0){ fail("ant-value","ant-note","Fill in A, B, C and the temperature.","ant-unit"); return; }
    var n = say("ant-value","ant-note",num(Math.pow(10, A - B / (C + T)), 6),"ant-unit","mmHg");
    n.textContent = "Antoine constants are valid only inside their own temperature range.";
  });
  /* ---------- 18. LMTD ---------- */
  $("lm-form").addEventListener("submit", function(e){
    e.preventDefault();
    var a = val("lm-hi"), b = val("lm-ho"), c = val("lm-ci"), d = val("lm-co"), par = $("lm-mode").value === "par";
    if(![a,b,c,d].every(isFinite)){ fail("lm-value","lm-note","Fill in all four temperatures.","lm-unit"); return; }
    var d1 = par ? a - c : a - d, d2 = par ? b - d : b - c;
    if(d1 <= 0 || d2 <= 0){ fail("lm-value","lm-note","Both end temperature differences must be above zero.","lm-unit"); return; }
    var L = Math.abs(d1 - d2) < 1e-9 ? d1 : (d1 - d2) / Math.log(d1 / d2);
    var n = say("lm-value","lm-note",num(L,6),"lm-unit","K");
    n.textContent = "The log mean of the temperature differences at the two ends.";
  });
  /* ---------- 19. Reynolds ---------- */
  $("re-form").addEventListener("submit", function(e){
    e.preventDefault();
    var r = val("re-rho"), v = val("re-v"), D = val("re-d"), mu = val("re-mu");
    if(![r,v,D,mu].every(isFinite) || r <= 0 || v <= 0 || D <= 0 || mu <= 0){ fail("re-value","re-note","All four values must be above zero."); return; }
    var Re = r * v * D / mu;
    var n = say("re-value","re-note",num(Re,6));
    n.textContent = Re < 2300 ? "Laminar flow (Re below 2300)." : (Re > 4000 ? "Turbulent flow (Re above 4000)." : "Transitional flow (Re between 2300 and 4000).");
  });

  /* ---------- 20. equation balancer ---------- */
  function balanceEq(eq){
    var parts = eq.split(/->|=>|→|=/);
    if(parts.length !== 2) throw new Error("Write the equation with an arrow, for example Fe + O2 -> Fe2O3.");
    var sp = [], sg = [];
    [0,1].forEach(function(side){
      var terms = parts[side].split("+");
      if(!parts[side].trim()) throw new Error("Both sides of the equation need at least one chemical formula.");
      terms.forEach(function(term){
        var t = term.replace(/\s+/g,"");
        if(!t) throw new Error("Remove empty terms around the plus signs.");
        var coefficient = t.match(/^(\d+(?:\.\d+)?)([A-Z(].*)$/);
        if(coefficient){
          if(Number(coefficient[1]) <= 0) throw new Error("Stoichiometric coefficients must be greater than zero.");
          t = coefficient[2];
        }
        formulaCounts(t);
        sp.push(t); sg.push(side ? -1 : 1);
      });
    });
    if(sp.length < 2) throw new Error("Write the equation with an arrow, for example Fe + O2 -> Fe2O3.");
    var cn = sp.map(function(f){ return formulaCounts(f); }), els = {};
    cn.forEach(function(c){ for(var k in c) els[k] = 1; });
    var M = Object.keys(els).map(function(e){ return sp.map(function(_,j){ return sg[j] * (cn[j][e] || 0); }); });
    var rows = M.length, cols = sp.length, piv = [], r = 0, c, i, k, f;
    for(c = 0; c < cols && r < rows; c++){
      var b = r; for(i = r; i < rows; i++) if(Math.abs(M[i][c]) > Math.abs(M[b][c])) b = i;
      if(Math.abs(M[b][c]) < 1e-9) continue;
      var t = M[r]; M[r] = M[b]; M[b] = t;
      f = M[r][c]; for(k = 0; k < cols; k++) M[r][k] /= f;
      for(i = 0; i < rows; i++) if(i !== r){ f = M[i][c]; for(k = 0; k < cols; k++) M[i][k] -= f * M[r][k]; }
      piv.push(c); r++;
    }
    if(piv.length !== cols - 1) throw new Error("This equation cannot be balanced to a single answer. Check the formulas.");
    var free = 0; for(c = 0; c < cols; c++) if(piv.indexOf(c) < 0) free = c;
    var x = []; for(c = 0; c < cols; c++) x[c] = 0; x[free] = 1;
    piv.forEach(function(pc, ri){ x[pc] = -M[ri][free]; });
    for(k = 1; k <= 2000; k++){
      var ok = x.every(function(v){ var y = v * k; return y > 0.5 && Math.abs(y - Math.round(y)) < 1e-6; });
      if(ok) break;
    }
    if(k > 2000) throw new Error("This equation cannot be balanced to a single answer. Check the formulas.");
    var co = x.map(function(v){ return Math.round(v * k); });
    function side2(s0){ return sp.map(function(f2, j){ return sg[j] === s0 ? (co[j] > 1 ? co[j] : "") + f2 : null; }).filter(Boolean).join(" + "); }
    return side2(1) + " -> " + side2(-1);
  }
  $("bal-form").addEventListener("submit", function(e){
    e.preventDefault();
    try{ var n = say("bal-value","bal-note",balanceEq($("bal-eq").value)); n.textContent = "Every element has the same number of atoms on both sides."; }
    catch(err){ fail("bal-value","bal-note",err.message); }
  });
  /* ---------- 21-22. Raoult: bubble/dew and flash ---------- */
  function psat(key, T){ var p = ANT[key]; return Math.pow(10, p[0] - p[1] / (p[2] + T)); }
  function bisect(f, lo, hi){
    var flo = f(lo), fhi = f(hi);
    if(!isFinite(flo) || !isFinite(fhi) || flo * fhi > 0) return null;
    for(var i = 0; i < 200; i++){ var m = (lo + hi) / 2, fm = f(m); if(flo * fm <= 0){ hi = m; } else { lo = m; flo = fm; } }
    return (lo + hi) / 2;
  }
  function setv(id, t){ $(id).textContent = t; }
  $("bd-form").addEventListener("submit", function(e){
    e.preventDefault();
    var a = $("bd-a").value, b = $("bd-b").value, x = val("bd-x"), P = val("bd-p");
    ["bd-tb","bd-td","bd-y"].forEach(function(i){ setv(i,"-"); });
    if(a === b || !isFinite(x) || x < 0 || x > 1 || !isFinite(P) || P <= 0){ fail("bd-tb","bd-note","Pick two different compounds, a mole fraction between 0 and 1, and a pressure above zero."); return; }
    var tb = bisect(function(T){ return x * psat(a,T) + (1-x) * psat(b,T) - P; }, -100, 400);
    var td = bisect(function(T){ return x * P / psat(a,T) + (1-x) * P / psat(b,T) - 1; }, -100, 400);
    if(tb === null || td === null){ fail("bd-tb","bd-note","No solution between -100 and 400 C for these inputs."); return; }
    setv("bd-tb", num(tb,5)); setv("bd-td", num(td,5)); setv("bd-y", num(x * psat(a,tb) / P, 4));
    var n = $("bd-note"); n.className = "note"; n.textContent = "Antoine constants are valid only inside their own temperature range.";
  });
  $("fl-form").addEventListener("submit", function(e){
    e.preventDefault();
    var a = $("fl-a").value, b = $("fl-b").value, z = val("fl-z"), T = val("fl-t"), P = val("fl-p");
    ["fl-v","fl-x","fl-y"].forEach(function(i){ setv(i,"-"); });
    if(a === b || !isFinite(z) || z < 0 || z > 1 || !isFinite(T) || !isFinite(P) || P <= 0){ fail("fl-v","fl-note","Pick two different compounds, a mole fraction between 0 and 1, a temperature and a pressure above zero."); return; }
    var K1 = psat(a,T) / P, K2 = psat(b,T) / P;
    function f(v){ return z * (K1-1) / (1 + v*(K1-1)) + (1-z) * (K2-1) / (1 + v*(K2-1)); }
    var n = $("fl-note"); n.className = "note";
    if(f(0) <= 0){ setv("fl-v","0"); n.textContent = "Subcooled liquid: no vapor forms at this temperature and pressure."; return; }
    if(f(1) >= 0){ setv("fl-v","1"); n.textContent = "Superheated vapor: all of the feed is vapor."; return; }
    var v = bisect(f, 0, 1), xa = z / (1 + v*(K1-1));
    setv("fl-v", num(v,5)); setv("fl-x", num(xa,4)); setv("fl-y", num(K1*xa,4));
    n.textContent = "Antoine constants are valid only inside their own temperature range.";
  });
  /* ---------- 23. Nernst ---------- */
  $("ne-form").addEventListener("submit", function(e){
    e.preventDefault();
    var E0 = val("ne-e"), nn = val("ne-n"), T = val("ne-t"), Q = val("ne-q");
    if(![E0,nn,T,Q].every(isFinite) || nn <= 0 || Q <= 0 || T + 273.15 <= 0){ fail("ne-value","ne-note","Electrons and Q must be above zero."); return; }
    var E = E0 - (8.314462618 * (T + 273.15) / (nn * 96485.33212)) * Math.log(Q);
    var n = say("ne-value","ne-note",num(E,5)); n.textContent = "Natural logarithm of Q, with R = 8.314 J/(mol K) and F = 96485 C/mol.";
  });
  /* ---------- 24. Arrhenius ---------- */
  $("ar-form").addEventListener("submit", function(e){
    e.preventDefault();
    var A = val("ar-a"), Ea = val("ar-e"), T = val("ar-t");
    if(![A,Ea,T].every(isFinite) || A <= 0 || T + 273.15 <= 0){ fail("ar-value","ar-note","A must be above zero and the temperature above absolute zero.","ar-unit"); return; }
    var n = say("ar-value","ar-note",num(A * Math.exp(-Ea * 1000 / (8.314462618 * (T + 273.15))), 5),"ar-unit","same unit as A");
    n.textContent = "The unit of k is the unit of A.";
  });

  /* ---------- share ---------- */
  $("share-btn").addEventListener("click", function(){
    var btn = this;
    var url = location.href;
    if(navigator.share){
      navigator.share({ title: document.title, url: url }).catch(function(){});
      return;
    }
    if(navigator.clipboard && navigator.clipboard.writeText){
      navigator.clipboard.writeText(url).then(function(){
        btn.textContent = "Link copied";
        setTimeout(function(){ btn.textContent = "Share this page"; }, 2000);
      }).catch(function(){
        btn.textContent = "Copy the address bar";
      });
    } else {
      btn.textContent = "Copy the address bar";
    }
  });

  /* ---------- first run ---------- */
  runMolarMass();
  fillUnits();
  ["dil-form","mol-form","ph-form","buf-form","gas-form","beer-form","hl-form","yield-form","gibbs-form","moles-form","conv-form","lim-form","pc-form","emp-form","tit-form"]
    .forEach(function(id){ $(id).dispatchEvent(new Event("submit")); });
})();


(function(){
"use strict";
var FA={
"Chemistry calculators that just work":"ماشین‌حساب‌های شیمی، آماده‌ی استفاده",
"Twenty-four free calculators for the problems that come up every week in general chemistry and lab work: molar mass, dilution, molarity, pH and buffers, gas laws, spectroscopy, kinetics, yield, thermodynamics, stoichiometry and unit conversion. No sign-up, and every calculation runs in your browser.":"بیست‌وچهار ماشین‌حساب رایگان برای مسئله‌هایی که هر هفته در شیمی عمومی و کار آزمایشگاهی پیش می‌آید: جرم مولی، رقت، مولاریته، pH و بافر، قوانین گاز، اسپکتروسکوپی، سینتیک، بازده، ترمودینامیک، استوکیومتری و تبدیل واحد. بدون ثبت‌نام، و همه‌ی محاسبات در مرورگر خودت انجام می‌شود.",
"Molar mass":"جرم مولی",
"Dilution":"رقت",
"Molarity":"مولاریته",
"Buffer pH":"pH بافر",
"Ideal gas":"گاز ایده‌آل",
"Beer-Lambert":"بیر-لامبرت",
"Half-life":"نیمه‌عمر",
"Percent yield":"بازده درصدی",
"Gibbs energy":"انرژی گیبس",
"Moles and particles":"مول و ذرات",
"Unit converter":"تبدیل واحد",
"Limiting reagent":"واکنش‌دهنده‌ی محدودکننده",
"Percent composition":"درصد جرمی",
"Empirical formula":"فرمول تجربی",
"Titration":"تیتراسیون",
"Share this page":"اشتراک‌گذاری این صفحه",
"Molar mass calculator":"ماشین‌حساب جرم مولی",
"Type a formula the way you would write it. Parentheses, brackets and hydrates are supported.":"فرمول را همان‌طور که می‌نویسی وارد کن. پرانتز، براکت و هیدرات پشتیبانی می‌شود.",
"Chemical formula":"فرمول شیمیایی",
"Calculate":"محاسبه",
"Dilution calculator":"ماشین‌حساب رقت",
"Uses C1 V1 = C2 V2. Give the stock solution and the volume you dilute it to.":"از رابطه‌ی C1 V1 = C2 V2 استفاده می‌کند. محلول مادر و حجم نهایی را بده.",
"Stock concentration (M)":"غلظت محلول مادر (M)",
"Stock volume used (mL)":"حجم برداشته‌شده از محلول مادر (mL)",
"Final volume (mL)":"حجم نهایی (mL)",
"Molarity calculator":"ماشین‌حساب مولاریته",
"Turn a mass of solid and a volume of solution into a concentration. Leave the molar mass empty to have it read from the formula.":"جرم ماده‌ی جامد و حجم محلول را به غلظت تبدیل می‌کند. جرم مولی را خالی بگذار تا از فرمول خوانده شود.",
"Mass (g)":"جرم (g)",
"Formula (optional)":"فرمول (اختیاری)",
"Molar mass (g/mol, optional)":"جرم مولی (g/mol، اختیاری)",
"Solution volume (mL)":"حجم محلول (mL)",
"pH calculator":"ماشین‌حساب pH",
"For strong acids and bases we assume complete dissociation. Weak acids need Ka, weak bases need Kb, and buffers need the buffer calculator below.":"برای اسیدها و بازهای قوی تفکیک کامل فرض می‌شود. اسید ضعیف به Ka، باز ضعیف به Kb و بافر به ماشین‌حساب بافر پایین‌تر نیاز دارد.",
"Input":"ورودی",
"Hydrogen ion concentration (M)":"غلظت یون هیدروژن (M)",
"Strong acid, monoprotic (M)":"اسید قوی تک‌پروتونی (M)",
"Strong acid, diprotic (M)":"اسید قوی دوپروتونی (M)",
"Strong base, one OH- (M)":"باز قوی با یک OH- (M)",
"Strong base, two OH- (M)":"باز قوی با دو OH- (M)",
"Weak acid, given Ka":"اسید ضعیف با Ka داده‌شده",
"Weak base, given Kb":"باز ضعیف با Kb داده‌شده",
"Ka / Kb":"Ka یا Kb",
"Concentration (M)":"غلظت (M)",
"Buffer pH calculator (Henderson-Hasselbalch)":"ماشین‌حساب pH بافر (هندرسون-هاسلبالش)",
"pH = pKa + log([A-] / [HA]). Use it for a weak acid with its conjugate base, or for a weak base with its conjugate acid.":"pH = pKa + log([A-] / [HA]). برای اسید ضعیف همراه باز مزدوجش، یا باز ضعیف همراه اسید مزدوجش.",
"pKa of the acid":"pKa اسید",
"Conjugate base [A-] (M)":"باز مزدوج [A-] (M)",
"Weak acid [HA] (M)":"اسید ضعیف [HA] (M)",
"Ideal gas law calculator":"ماشین‌حساب قانون گاز ایده‌آل",
"P V = n R T. Fill in three of the four fields and leave the one you want empty.":"P V = n R T. سه تا از چهار خانه را پر کن و آن یکی که می‌خواهی خالی بگذار.",
"Pressure (atm)":"فشار (atm)",
"Volume (L)":"حجم (L)",
"Amount (mol)":"مقدار ماده (mol)",
"Temperature (C)":"دما (C)",
"leave empty to solve":"خالی بگذار تا حل شود",
"Beer-Lambert calculator":"ماشین‌حساب بیر-لامبرت",
"A = e b c. Leave one field empty and it is solved for. Absorbance is dimensionless, the molar absorptivity is in L mol-1 cm-1 and the path length in cm.":"A = e b c. یک خانه را خالی بگذار تا حل شود. جذب بی‌بعد است، ضریب جذب مولی بر حسب L mol-1 cm-1 و طول مسیر بر حسب cm.",
"Absorbance A":"جذب A",
"Molar absorptivity e":"ضریب جذب مولی e",
"Path length b (cm)":"طول مسیر b (cm)",
"Concentration c (M)":"غلظت c (M)",
"Half-life calculator":"ماشین‌حساب نیمه‌عمر",
"How much of a substance is left after a given time, for first order decay.":"چقدر از ماده بعد از گذشت زمان مشخصی باقی می‌ماند، برای واپاشی مرتبه‌ی اول.",
"Starting amount":"مقدار اولیه",
"Half-life":"نیمه‌عمر",
"Elapsed time":"زمان سپری‌شده",
"Remaining amount":"مقدار باقی‌مانده",
"Enter any three values and leave the one you want to calculate empty.":"سه مقدار را وارد کن و مقداری را که می‌خواهی محاسبه شود خالی بگذار.",
"Amounts must share one unit; the two time values must share one unit.":"مقدارها باید هم‌واحد و دو زمان نیز هم‌واحد باشند.",
"remaining amount":"مقدار باقی‌مانده",
"starting amount":"مقدار اولیه",
"half-life":"نیمه‌عمر",
"elapsed time":"زمان سپری‌شده",
"The result uses first-order decay: N = N0 x (1/2)^(t / t1/2). Amounts must share one unit, and both time values must share one unit.":"نتیجه بر اساس واپاشی مرتبهٔ اول است: N = N0 × (1/2)^(t / t1/2). مقدارها باید هم‌واحد و دو زمان نیز هم‌واحد باشند.",
"ΔG is approximately zero: the system is at equilibrium.":"ΔG تقریباً صفر است؛ سامانه در تعادل قرار دارد.",
"The amount and the two times only need the same unit, for example grams and years.":"مقدار و دو زمان فقط باید هم‌واحد باشند، مثلاً گرم و سال.",
"Percent yield calculator":"ماشین‌حساب بازده درصدی",
"Actual yield divided by theoretical yield, times one hundred.":"بازده واقعی تقسیم بر بازده نظری، ضرب در صد.",
"Actual yield (g)":"بازده واقعی (g)",
"Theoretical yield (g)":"بازده نظری (g)",
"Gibbs free energy calculator":"ماشین‌حساب انرژی آزاد گیبس",
"dG = dH - T dS. Enter enthalpy in kJ/mol, entropy in J/(mol K) and temperature in Celsius.":"dG = dH - T dS. آنتالپی بر حسب kJ/mol، آنتروپی بر حسب J/(mol K) و دما بر حسب سلسیوس.",
"Enthalpy dH (kJ/mol)":"آنتالپی dH (kJ/mol)",
"Entropy dS (J/mol K)":"آنتروپی dS (J/mol K)",
"Moles and particles calculator":"ماشین‌حساب مول و ذرات",
"From a mass and a molar mass to moles, millimoles and the number of particles.":"از جرم و جرم مولی به مول، میلی‌مول و تعداد ذرات.",
"Chemistry unit converter":"تبدیل واحد شیمی",
"Pressure, volume, energy and temperature, the four that cause the most mistakes in lab calculations.":"فشار، حجم، انرژی و دما؛ چهار تبدیلی که بیشترین اشتباه را در محاسبات آزمایشگاه می‌سازند.",
"Quantity":"کمیت",
"Value":"مقدار",
"From":"از",
"To":"به",
"Pressure":"فشار",
"Volume":"حجم",
"Energy":"انرژی",
"Temperature":"دما",
"Convert":"تبدیل کن",
"⇄ Swap":"⇄ جابه‌جایی",
"Swap units":"جابه‌جایی واحدها",
"Limiting reagent calculator":"ماشین‌حساب واکنش‌دهنده‌ی محدودکننده",
"Give the balanced equation and a mass for every reactant. The calculator finds which one runs out first, how much of each product forms, and what is left over.":"معادله‌ی موازنه‌شده و جرم هر واکنش‌دهنده را بده. ماشین‌حساب می‌گوید کدام اول تمام می‌شود، از هر فرآورده چقدر می‌سازد و چه چیزی اضافه می‌ماند.",
"Balanced equation":"معادله‌ی موازنه‌شده",
"Percent composition calculator":"ماشین‌حساب درصد جرمی",
"The mass percent of every element in a formula.":"درصد جرمی هر عنصر در یک فرمول.",
"Empirical formula calculator":"ماشین‌حساب فرمول تجربی",
"Enter the mass of each element in the sample, one per line as element and grams, for example O 53.3. The simplest whole-number ratio is found for you.":"جرم هر عنصر در نمونه را وارد کن، هر خط یک عنصر و جرمش، مثلاً O 53.3. ساده‌ترین نسبت عدد صحیح پیدا می‌شود.",
"Element and mass (g)":"عنصر و جرم (g)",
"Acid-base titration calculator":"ماشین‌حساب تیتراسیون اسید و باز",
"Find the unknown concentration from the volume of titrant that reached the endpoint. Set the mole ratio for reactions that are not one to one, for example 2 when the known solution is H2SO4 and the unknown is NaOH.":"غلظت مجهول را از حجم تیترانتی که به نقطه‌ی پایانی رسیده پیدا کن. برای واکنش‌هایی که یک‌به‌یک نیستند نسبت مولی را تنظیم کن، مثلاً ۲ وقتی محلول معلوم H2SO4 و مجهول NaOH است.",
"Known concentration (M)":"غلظت معلوم (M)",
"Volume of known solution (mL)":"حجم محلول معلوم (mL)",
"Volume of unknown solution (mL)":"حجم محلول مجهول (mL)",
"How these calculators work":"این ماشین‌حساب‌ها چطور کار می‌کنند",
"Molar mass from a formula":"جرم مولی از روی فرمول",
"Each element's standard atomic weight is multiplied by the number of its atoms and the results are added. A subscript after a parenthesis multiplies everything inside it, so Ca(OH)2 counts one calcium, two oxygens and two hydrogens. A hydrate written with a middle dot, such as CuSO4·5H2O, adds five water molecules on top of the salt.":"جرم اتمی استاندارد هر عنصر در تعداد اتم‌هایش ضرب و نتیجه‌ها جمع می‌شود. عدد زیر پرانتز همه‌ی داخل آن را ضرب می‌کند، پس در Ca(OH)2 یک کلسیم، دو اکسیژن و دو هیدروژن داریم. هیدراتی که با نقطه‌ی وسط نوشته می‌شود، مثل CuSO4·5H2O، پنج مولکول آب روی نمک اضافه می‌کند.",
"Which concentration calculator you need":"کدام ماشین‌حساب غلظت را لازم داری",
"If you have a solid and a final volume, use the molarity calculator. If you are diluting a stock solution you already have, use the dilution calculator, which solves C1 V1 = C2 V2 for the final concentration. If you know the pH and want the concentration, the pH calculator works backwards from the hydrogen ion concentration.":"اگر جامد و حجم نهایی داری، از ماشین‌حساب مولاریته استفاده کن. اگر محلول مادری را رقیق می‌کنی، ماشین‌حساب رقت رابطه‌ی C1 V1 = C2 V2 را برای غلظت نهایی حل می‌کند. اگر pH را داری و غلظت را می‌خواهی، ماشین‌حساب pH از غلظت یون هیدروژن به عقب برمی‌گردد.",
"What the results assume":"نتایج چه فرض‌هایی دارند",
"Ideal gas behaviour, complete dissociation for strong acids and bases, additive volumes when diluting, and a linear absorbance response for Beer-Lambert. Real solutions deviate, especially above about 0.1 M, and absorbance stops being linear past roughly A = 1. Check the assumption before you put a number in a report.":"رفتار گاز ایده‌آل، تفکیک کامل برای اسیدها و بازهای قوی، حجم‌های جمع‌شدنی در رقت، و پاسخ خطی جذب در بیر-لامبرت. محلول‌های واقعی انحراف دارند، مخصوصاً بالای حدود ۰٫۱ مولار، و جذب بعد از حدود A = 1 دیگر خطی نیست. قبل از گذاشتن عدد در گزارش، فرض را چک کن.",
"Questions":"پرسش‌های پرتکرار",
"Where do the atomic weights come from?":"جرم‌های اتمی از کجا آمده‌اند؟",
"Standard atomic weights as published by IUPAC, rounded to the precision normally used in coursework, so a molar mass here can differ in the last decimal from a textbook table.":"جرم‌های اتمی استاندارد منتشرشده‌ی IUPAC، با دقتی که معمولاً در درس‌ها استفاده می‌شود؛ پس ممکن است رقم آخر با جدول کتابت فرق کند.",
"Which formulas does the molar mass calculator understand?":"ماشین‌حساب جرم مولی چه فرمول‌هایی را می‌فهمد؟",
"Element symbols with counts, nested parentheses and brackets, and hydrates written with a middle dot, for example CuSO4·5H2O or (NH4)2Cr2O7. Charges and reaction arrows are not part of a formula and are ignored.":"نماد عنصرها با تعدادشان، پرانتز و براکت تودرتو، و هیدرات‌هایی که با نقطه‌ی وسط نوشته می‌شوند، مثل CuSO4·5H2O یا (NH4)2Cr2O7. بار و فلش واکنش جزو فرمول نیست و نادیده گرفته می‌شود.",
"Does the pH calculator work for weak acids?":"ماشین‌حساب pH برای اسید ضعیف هم کار می‌کند؟",
"Yes. Choose weak acid or weak base, enter Ka or Kb, and the equilibrium is solved exactly. For a weak acid together with its conjugate base, use the buffer calculator with the pKa of the acid.":"بله. اسید ضعیف یا باز ضعیف را انتخاب کن و Ka یا Kb را وارد کن تا تعادل دقیق حل شود. برای اسید ضعیف همراه با باز مزدوجش، از ماشین‌حساب بافر با pKa اسید استفاده کن.",
"What is the difference between molarity and molality?":"فرق مولاریته و مولالیته چیست؟",
"Molarity is moles of solute per litre of solution and shifts a little when the solution warms up and expands. Molality is moles of solute per kilogram of solvent and does not depend on temperature, which is why it is used for boiling point and freezing point work.":"مولاریته مول حل‌شونده در لیتر محلول است و با گرم شدن و انبساط کمی تغییر می‌کند. مولالیته مول حل‌شونده در کیلوگرم حلال است و به دما بستگی ندارد؛ برای همین در محاسبه‌ی نقطه‌ی جوش و انجماد استفاده می‌شود.",
"Can I use these results in a lab report?":"می‌شود از این نتایج در گزارش آزمایشگاه استفاده کرد؟",
"Yes, but state the assumptions: ideal gas behaviour, complete dissociation, additive volumes, linear absorbance. Report the value with the significant figures your data actually supports.":"بله، ولی فرض‌ها را بنویس: رفتار گاز ایده‌آل، تفکیک کامل، حجم‌های جمع‌شدنی، جذب خطی. عدد را با تعداد رقم معنی‌داری که داده‌هایت پشتیبانی می‌کند گزارش کن.",
"Is anything sent to a server?":"چیزی به سرور فرستاده می‌شود؟",
"No. Every calculation happens in your browser and nothing you type leaves the page.":"نه. همه‌ی محاسبات در مرورگر خودت انجام می‌شود و چیزی که تایپ می‌کنی از صفحه بیرون نمی‌رود.",
"Free chemistry calculators for students and lab work.":"ماشین‌حساب‌های رایگان شیمی برای دانشجوها و کار آزمایشگاهی.",
"Atomic weights: IUPAC standard atomic weights. Calculations assume ideal behaviour. R = 0.0820574 L atm / (mol K).":"جرم‌های اتمی: مقادیر استاندارد IUPAC. محاسبات رفتار ایده‌آل را فرض می‌کنند. R = 0.0820574 L atm / (mol K).",
"Element":"عنصر",
"Atoms":"تعداد اتم",
"Mass (g/mol)":"جرم (g/mol)",
"Mass %":"درصد جرمی",
"Reactant":"واکنش‌دهنده",
"Product":"فرآورده",
"Moles":"مول",
"Moles / coefficient":"مول ÷ ضریب",
"Role":"نقش",
"limiting":"محدودکننده",
"in excess":"اضافی",
"M final":"M نهایی",
"M unknown":"M مجهول",
"remaining":"باقی‌مانده",
"absorbance":"جذب",
"empirical formula":"فرمول تجربی",
"Search calculators…":"جستجوی ماشین‌حساب‌ها…",
"Search calculators":"جستجوی ماشین‌حساب‌ها",
"Back to top":"بازگشت به بالا",
"No calculator matches your search.":"هیچ ماشین‌حسابی با جستجوی تو پیدا نشد.",
"none":"هیچ",
"Type a formula first.":"اول یک فرمول بنویس.",
"No elements found in that formula.":"هیچ عنصری در این فرمول پیدا نشد.",
"Bad number":"عدد نامعتبر",
"Fill in all three fields, and the final volume must be above zero.":"هر سه خانه را پر کن؛ حجم نهایی هم باید بزرگ‌تر از صفر باشد.",
"Give a valid formula or a molar mass.":"یک فرمول معتبر یا جرم مولی بده.",
"Mass and volume must be numbers, and volume above zero.":"جرم و حجم باید عدد باشند و حجم بزرگ‌تر از صفر.",
"Concentration must be a number above zero.":"غلظت باید عددی بزرگ‌تر از صفر باشد.",
"Enter a Ka or Kb above zero.":"یک Ka یا Kb بزرگ‌تر از صفر وارد کن.",
"Both concentrations must be above zero, and pKa must be a number.":"هر دو غلظت باید بزرگ‌تر از صفر باشند و pKa عدد باشد.",
"Leave exactly one field empty, the one you want solved.":"فقط یک خانه را خالی بگذار؛ همان که می‌خواهی حل شود.",
"Volume, amount and temperature must be above zero.":"حجم، مقدار ماده و دما باید بزرگ‌تر از صفر باشند.",
"Pressure, amount and temperature must be above zero.":"فشار، مقدار ماده و دما باید بزرگ‌تر از صفر باشند.",
"Pressure, volume and temperature must be above zero.":"فشار، حجم و دما باید بزرگ‌تر از صفر باشند.",
"Pressure, volume and amount must be above zero.":"فشار، حجم و مقدار ماده باید بزرگ‌تر از صفر باشند.",
"Absorptivity, path length and concentration must be above zero.":"ضریب جذب، طول مسیر و غلظت باید بزرگ‌تر از صفر باشند.",
"Absorbance, path length and concentration must be above zero.":"جذب، طول مسیر و غلظت باید بزرگ‌تر از صفر باشند.",
"Absorbance, absorptivity and concentration must be above zero.":"جذب، ضریب جذب و غلظت باید بزرگ‌تر از صفر باشند.",
"Absorbance, absorptivity and path length must be above zero.":"جذب، ضریب جذب و طول مسیر باید بزرگ‌تر از صفر باشند.",
"The half-life must be above zero and the time cannot be negative.":"نیمه‌عمر باید بزرگ‌تر از صفر باشد و زمان منفی نباشد.",
"Fill in exactly three fields and leave the quantity you want to calculate empty.":"دقیقاً سه خانه را پر کن و خانه‌ی کمیتی را که می‌خواهی محاسبه شود خالی بگذار.",
"Starting amount and elapsed time cannot be negative; half-life must be above zero.":"مقدار اولیه و زمان سپری‌شده نمی‌توانند منفی باشند؛ نیمه‌عمر باید بزرگ‌تر از صفر باشد.",
"Remaining amount and elapsed time cannot be negative; half-life must be above zero.":"مقدار باقی‌مانده و زمان سپری‌شده نمی‌توانند منفی باشند؛ نیمه‌عمر باید بزرگ‌تر از صفر باشد.",
"To calculate half-life, use a positive starting amount, a smaller positive remaining amount, and positive elapsed time.":"برای محاسبه‌ی نیمه‌عمر، مقدار اولیه و مقدار باقی‌مانده‌ی مثبت (کوچک‌تر از مقدار اولیه) و زمان سپری‌شده‌ی مثبت وارد کن.",
"To calculate elapsed time, use a positive starting amount, a smaller or equal positive remaining amount, and a positive half-life.":"برای محاسبه‌ی زمان سپری‌شده، مقدار اولیه و مقدار باقی‌مانده‌ی مثبت (کوچک‌تر یا مساوی مقدار اولیه) و نیمه‌عمر مثبت وارد کن.",
"These values do not produce a finite, physically meaningful result.":"این مقادیر نتیجه‌ای متناهی و از نظر فیزیکی معنادار تولید نمی‌کنند.",
"Unexpected closing parenthesis.":"پرانتز بسته‌ی اضافی وجود دارد.",
"Empty parentheses are not a chemical formula.":"پرانتز خالی فرمول شیمیایی معتبری نیست.",
"A closing parenthesis is missing.":"پرانتز بسته وجود ندارد.",
"A hydrate dot must have a formula on both sides.":"در فرمول هیدرات، دو طرف نقطه باید فرمول داشته باشند.",
"Atom counts and multipliers must be greater than zero.":"تعداد اتم‌ها و ضریب‌ها باید بزرگ‌تر از صفر باشند.",
"Formula multipliers must be greater than zero.":"ضریب‌های فرمول باید بزرگ‌تر از صفر باشند.",
"Temperature cannot be below absolute zero.":"دما نمی‌تواند از صفر مطلق کمتر باشد.",
"Enter numeric values and a temperature at or above absolute zero.":"مقادیر عددی و دمای برابر یا بیشتر از صفر مطلق وارد کن.",
"Mass must be non-negative and solution volume must be above zero.":"جرم باید نامنفی و حجم محلول بزرگ‌تر از صفر باشد.",
"Use a non-negative stock concentration, a positive stock volume, and a final volume no smaller than the stock volume.":"غلظت محلول مادر باید نامنفی، حجم اولیه مثبت و حجم نهایی حداقل برابر حجم اولیه باشد.",
"Both sides of the equation need at least one chemical formula.":"هر دو سمت معادله باید دست‌کم یک فرمول شیمیایی داشته باشند.",
"Remove empty terms around the plus signs.":"عبارت خالی کنار علامت‌های جمع را حذف کن.",
"Stoichiometric coefficients must be greater than zero.":"ضرایب استوکیومتری باید بزرگ‌تر از صفر باشند.",
"Balance it before calculating the limiting reagent.":"پیش از محاسبهٔ واکنش‌دهندهٔ محدودکننده، معادله را موازنه کن.",
"The theoretical yield must be above zero.":"بازده نظری باید بزرگ‌تر از صفر باشد.",
"All three fields need a number.":"هر سه خانه به عدد نیاز دارند.",
"Mass must be a number.":"جرم باید عدد باشد.",
"Type a number to convert.":"عددی برای تبدیل بنویس.",
"Write the equation with an arrow, for example 2H2 + O2 -> 2H2O.":"معادله را با فلش بنویس، مثلاً 2H2 + O2 -> 2H2O.",
"No reactants on the left side.":"سمت چپ واکنش‌دهنده ندارد.",
"No product on the right side.":"سمت راست فرآورده ندارد.",
"Give a mass for every reactant.":"جرم هر واکنش‌دهنده را بده.",
"Each line should be an element and a mass, like O 53.3.":"هر خط باید یک عنصر و یک جرم باشد، مثل O 53.3.",
"Give at least two elements.":"حداقل دو عنصر بده.",
"Every mass must be above zero.":"هر جرم باید بزرگ‌تر از صفر باشد.",
"The ratios do not come out as small whole numbers. Check the masses.":"نسبت‌ها عدد صحیح کوچک نمی‌شوند. جرم‌ها را چک کن.",
"Volumes must be above zero and the concentration a number.":"حجم‌ها باید بزرگ‌تر از صفر باشند و غلظت عدد.",
"Link copied":"لینک کپی شد",
"Copy the address bar":"آدرس را از نوار مرورگر کپی کن",
"<strong>Chem Tools</strong> by Taha Baghiani. Free chemistry calculators for students and lab work.":"<strong>Chem Tools</strong> ساخته‌ی طاها باغیانی. ماشین‌حساب‌های رایگان شیمی برای دانشجوها و کار آزمایشگاهی.",
"Telegram: <a href=\"https://t.me/Tahabaghiani\" rel=\"me noopener\">@Tahabaghiani</a>":"تلگرام: <a href=\"https://t.me/Tahabaghiani\" rel=\"me noopener\">@Tahabaghiani</a>",
"Vapor pressure":"فشار بخار",
"Heat exchanger LMTD":"LMTD مبدل حرارتی",
"Reynolds number":"عدد رینولدز",
"Vapor pressure (Antoine)":"فشار بخار (آنتوان)",
"log10 P = A - B / (C + T), with P in mmHg and T in Celsius. Pick a compound or type your own constants.":"log10 P = A - B / (C + T) که P بر حسب mmHg و T بر حسب سلسیوس است. یک ماده انتخاب کن یا ثابت‌های خودت را وارد کن.",
"Compound":"ماده",
"Water":"آب",
"Ethanol":"اتانول",
"Benzene":"بنزن",
"Acetone":"استون",
"Methanol":"متانول",
"Custom":"دلخواه",
"Fill in A, B, C and the temperature.":"A، B، C و دما را وارد کن.",
"Antoine constants are valid only inside their own temperature range.":"ثابت‌های آنتوان فقط در بازه‌ی دمایی خودشان معتبرند.",
"Log mean temperature difference for a counter-current or co-current heat exchanger.":"میانگین لگاریتمی اختلاف دما برای مبدل حرارتی هم‌جهت یا غیرهم‌جهت (ناهمسو).",
"Flow arrangement":"آرایش جریان",
"Counter-current":"غیرهم‌جهت (ناهمسو)",
"Co-current":"هم‌جهت (همسو)",
"Hot in (C)":"ورودی گرم (C)",
"Hot out (C)":"خروجی گرم (C)",
"Cold in (C)":"ورودی سرد (C)",
"Cold out (C)":"خروجی سرد (C)",
"Fill in all four temperatures.":"هر چهار دما را وارد کن.",
"Both end temperature differences must be above zero.":"اختلاف دما در هر دو سر مبدل باید بزرگ‌تر از صفر باشد.",
"The log mean of the temperature differences at the two ends.":"میانگین لگاریتمی اختلاف دما در دو سر مبدل.",
"Re = density x velocity x diameter / viscosity, for flow in a pipe.":"Re = چگالی × سرعت × قطر ÷ گران‌روی، برای جریان در لوله.",
"Density (kg/m3)":"چگالی (kg/m3)",
"Velocity (m/s)":"سرعت (m/s)",
"Pipe diameter (m)":"قطر لوله (m)",
"Viscosity (Pa s)":"گران‌روی (Pa s)",
"All four values must be above zero.":"هر چهار مقدار باید بزرگ‌تر از صفر باشند.",
"Laminar flow (Re below 2300).":"جریان آرام (Re کمتر از ۲۳۰۰).",
"Turbulent flow (Re above 4000).":"جریان آشفته (Re بیشتر از ۴۰۰۰).",
"Transitional flow (Re between 2300 and 4000).":"جریان گذرا (Re بین ۲۳۰۰ و ۴۰۰۰).",
"Moles of unknown per mole of known":"مول مجهول به ازای هر مول معلوم",
"C2 V2 = n C1 V1, with n the mole ratio you entered.":"C2 V2 = n C1 V1 که n همان نسبت مولی واردشده است.",
"Equation balancer":"موازنه‌ی معادله",
"Bubble and dew point":"نقطه‌ی حباب و شبنم",
"Flash separation":"جداسازی فلش",
"Nernst equation":"معادله‌ی نرنست",
"Arrhenius equation":"معادله‌ی آرنیوس",
"Type an unbalanced equation with an arrow. Coefficients are found so that every element balances.":"یک معادله‌ی موازنه‌نشده را با فلش بنویس. ضرایب طوری پیدا می‌شوند که همه‌ی عناصر موازنه شوند.",
"Unbalanced equation":"معادله‌ی موازنه‌نشده",
"Write the equation with an arrow, for example Fe + O2 -> Fe2O3.":"معادله را با فلش بنویس، مثلاً Fe + O2 -> Fe2O3.",
"This equation cannot be balanced to a single answer. Check the formulas.":"این معادله یک جواب یکتا ندارد. فرمول‌ها را بررسی کن.",
"Every element has the same number of atoms on both sides.":"تعداد اتم‌های هر عنصر در دو طرف برابر است.",
"Bubble and dew point (binary)":"نقطه‌ی حباب و شبنم (دوتایی)",
"Raoult law for an ideal binary mixture, with vapor pressures from the Antoine constants above.":"قانون رائول برای مخلوط دوتایی ایده‌آل، با فشار بخار از ثابت‌های آنتوان بالا.",
"Compound A":"ماده‌ی A",
"Compound B":"ماده‌ی B",
"Mole fraction of A (liquid x for bubble point; vapor y for dew point)":"کسر مولی A (x مایع برای نقطهٔ حباب؛ y بخار برای نقطهٔ شبنم)",
"Pressure (mmHg)":"فشار (mmHg)",
"Bubble point (C)":"نقطه‌ی حباب (C)",
"Dew point (C)":"نقطه‌ی شبنم (C)",
"Vapor mole fraction of A at the bubble point":"کسر مولی بخار A در نقطه‌ی حباب",
"Pick two different compounds, a mole fraction between 0 and 1, and a pressure above zero.":"دو ماده‌ی متفاوت، کسر مولی بین ۰ و ۱ و فشاری بالاتر از صفر انتخاب کن.",
"No solution between -100 and 400 C for these inputs.":"برای این ورودی‌ها بین ۱۰۰- و ۴۰۰ درجه‌ی سلسیوس جوابی نیست.",
"Flash separation (binary)":"جداسازی فلش (دوتایی)",
"Isothermal flash with Raoult law and the Rachford-Rice equation. Finds the vapor fraction and both compositions.":"فلش هم‌دما با قانون رائول و معادله‌ی راچفورد-رایس. کسر بخار و هر دو ترکیب را پیدا می‌کند.",
"Feed mole fraction of A":"کسر مولی A در خوراک",
"Vapor fraction V/F":"کسر بخار V/F",
"Liquid mole fraction of A":"کسر مولی مایع A",
"Vapor mole fraction of A":"کسر مولی بخار A",
"Pick two different compounds, a mole fraction between 0 and 1, a temperature and a pressure above zero.":"دو ماده‌ی متفاوت، کسر مولی بین ۰ و ۱، دما و فشاری بالاتر از صفر انتخاب کن.",
"Subcooled liquid: no vapor forms at this temperature and pressure.":"مایع زیرسرد: در این دما و فشار بخاری تشکیل نمی‌شود.",
"Superheated vapor: all of the feed is vapor.":"بخار فوق‌داغ: همه‌ی خوراک بخار است.",
"E = E0 - (R T / n F) ln Q, for a half-cell or a full cell.":"E = E0 - (R T / n F) ln Q، برای نیم‌سلول یا سلول کامل.",
"Standard potential E0 (V)":"پتانسیل استاندارد E0 (V)",
"Electrons transferred n":"تعداد الکترون‌های منتقل‌شده n",
"Reaction quotient Q":"خارج‌قسمت واکنش Q",
"Electrons and Q must be above zero.":"تعداد الکترون و Q باید بزرگ‌تر از صفر باشند.",
"Natural logarithm of Q, with R = 8.314 J/(mol K) and F = 96485 C/mol.":"لگاریتم طبیعی Q، با R = 8.314 J/(mol K) و F = 96485 C/mol.",
"k = A exp(-Ea / R T). Gives the rate constant at a temperature.":"k = A exp(-Ea / R T). ثابت سرعت را در یک دما می‌دهد.",
"Pre-exponential factor A":"عامل پیش‌نمایی A",
"Activation energy Ea (kJ/mol)":"انرژی فعال‌سازی Ea (kJ/mol)",
"A must be above zero and the temperature above absolute zero.":"A باید بزرگ‌تر از صفر و دما بالاتر از صفر مطلق باشد.",
"same unit as A":"هم‌واحد با A",
"The unit of k is the unit of A.":"یکای k همان یکای A است.",
"Other calculators":"ماشین‌حساب‌های دیگر"
};
var RULES=[
[/^The equation is not balanced for: (.+)\. Balance it before calculating the limiting reagent\.$/,function(m,a){return "معادله از نظر تعداد اتم‌های این عنصرها موازنه نیست: "+a+". پیش از محاسبهٔ واکنش‌دهندهٔ محدودکننده، آن را موازنه کن.";}],
[/^Degree of dissociation ([\d.,eE+-]+)%. This quadratic estimate neglects water autoionization; very dilute solutions may need a fuller equilibrium calculation\.$/,function(m,a){return "درجهٔ تفکیک "+a+"٪ است. این برآورد درجه‌دوم خودیونش آب را نادیده می‌گیرد؛ برای محلول‌های بسیار رقیق ممکن است محاسبهٔ تعادل کامل‌تری لازم باشد.";}],
[/^([\d.,eE+-]+) half-lives have elapsed; ([\d.,eE+-]+)% of the starting amount remains\.$/,function(m,a,b){return ""+a+" نیمه‌عمر گذشته و "+b+"٪ از مقدار اولیه باقی مانده است.";}],
[/^Molar mass of (.+)\.$/,function(m,a){return "جرم مولی "+a+".";}],
[/^Dilution factor ([\d.,eE+-]+)x\. You add about ([\d.,eE+-]+) mL of solvent to ([\d.,eE+-]+) mL of stock\.$/,function(m,a,b,c){return "ضریب رقت "+a+" برابر. حدود "+b+" میلی‌لیتر حلال به "+c+" میلی‌لیتر محلول مادر اضافه کن.";}],
[/^([\d.,eE+-]+) mol in ([\d.,eE+-]+) mL, using ([\d.,eE+-]+) g\/mol\. That is ([\d.,eE+-]+) mmol\.$/,function(m,a,b,c,d){return a+" مول در "+b+" میلی‌لیتر، با جرم مولی "+c+" گرم بر مول. یعنی "+d+" میلی‌مول.";}],
[/^pOH ([\d.]+), \[H\+\] ([\d.,eE+-]+) M, \[OH-\] ([\d.,eE+-]+) M\. Assumes 25 C and complete dissociation\.$/,function(m,a,b,c){return "pOH برابر "+a+"، [H+] برابر "+b+" مولار، [OH-] برابر "+c+" مولار. با فرض ۲۵ درجه و تفکیک کامل.";}],
[/^pOH ([\d.]+), \[H\+\] ([\d.,eE+-]+) M, \[OH-\] ([\d.,eE+-]+) M\. Assumes 25 C\. Degree of dissociation ([\d.,eE+-]+)%\. C\/K = ([\d.,eE+-]+)\. C\/K is below 400, so the approximation may be less accurate\.$/,function(m,poh,h,oh,a,ck){return "pOH برابر "+poh+"، [H+] برابر "+h+" مولار، [OH-] برابر "+oh+" مولار. با فرض ۲۵ درجه. درجه‌ی تفکیک "+a+" درصد، C/K برابر "+ck+". چون C/K کمتر از ۴۰۰ است، تقریب ممکن است دقت کمتری داشته باشد.";}],
[/^pOH ([\d.]+), \[H\+\] ([\d.,eE+-]+) M, \[OH-\] ([\d.,eE+-]+) M\. Assumes 25 C\. Degree of dissociation ([\d.,eE+-]+)%\. C\/K = ([\d.,eE+-]+)\. C\/K is at least 400, so the approximation is reasonable\.$/,function(m,poh,h,oh,a,ck){return "pOH برابر "+poh+"، [H+] برابر "+h+" مولار، [OH-] برابر "+oh+" مولار. با فرض ۲۵ درجه. درجه‌ی تفکیک "+a+" درصد، C/K برابر "+ck+". چون C/K دست‌کم ۴۰۰ است، تقریب منطقی است.";}],
[/^Ratio \[A-\]\/\[HA\] is ([\d.,eE+-]+)\. That is inside the useful buffering range\.$/,function(m,a){return "نسبت [A-] به [HA] برابر "+a+" است و داخل محدوده‌ی مفید بافر قرار دارد.";}],
[/^Ratio \[A-\]\/\[HA\] is ([\d.,eE+-]+)\. That is outside the useful buffering range, where the ratio should stay between 0\.1 and 10\.$/,function(m,a){return "نسبت [A-] به [HA] برابر "+a+" است و بیرون از محدوده‌ی مفید بافر؛ این نسبت باید بین ۰٫۱ و ۱۰ بماند.";}],
[/^R = 0\.0820574 L atm \/ \(mol K\), temperature ([\d.,eE+-]+) K\.$/,function(m,a){return "R = 0.0820574؛ دما "+a+" کلوین.";}],
[/^That is ([\d.,-]+) C\. R = 0\.0820574 L atm \/ \(mol K\)\.$/,function(m,a){return "یعنی "+a+" درجه‌ی سلسیوس. R = 0.0820574.";}],
[/^A = ([\d.,eE+-]+) x ([\d.,eE+-]+) x ([\d.,eE+-]+)\.$/,function(m,a,b,c){return "A = "+a+" × "+b+" × "+c+".";}],
[/^Molar absorptivity from A \/ \(b c\)\.$/,function(){return "ضریب جذب مولی از A ÷ (b c).";}],
[/^Path length from A \/ \(e c\)\.$/,function(){return "طول مسیر از A ÷ (e c).";}],
[/^Concentration from A \/ \(e b\)\.$/,function(){return "غلظت از A ÷ (e b).";}],
[/^(.*) Above about A = 1 the response usually stops being linear, so dilute and measure again\.$/,function(m,a){var t=tr(a);return (t===null?a:t)+" بالای حدود A = 1 پاسخ معمولاً دیگر خطی نیست، پس رقیق کن و دوباره اندازه بگیر.";}],
[/^That is ([\d.,eE+-]+) half-lives, so ([\d.,eE+-]+)% of the starting amount is left and ([\d.,eE+-]+) has decayed\.$/,function(m,a,b,c){return "یعنی "+a+" نیمه‌عمر؛ "+b+" درصد از مقدار اولیه باقی مانده و "+c+" واپاشیده شده.";}],
[/^You recovered ([\d.,eE+-]+) g of a possible ([\d.,eE+-]+) g\. Above 100% usually means the product is still wet or contains an impurity\.$/,function(m,a,b){return "از "+b+" گرم ممکن، "+a+" گرم به دست آوردی. بازده بالای ۱۰۰ درصد معمولاً یعنی فرآورده هنوز خیس است یا ناخالصی دارد.";}],
[/^You recovered ([\d.,eE+-]+) g of a possible ([\d.,eE+-]+) g\. A low yield is worth explaining in the discussion: losses in transfer, an incomplete reaction or a side reaction\.$/,function(m,a,b){return "از "+b+" گرم ممکن، "+a+" گرم به دست آوردی. بازده پایین را در بحث توضیح بده: هدر رفتن در انتقال، واکنش ناقص یا واکنش جانبی.";}],
[/^You recovered ([\d.,eE+-]+) g of a possible ([\d.,eE+-]+) g\.$/,function(m,a,b){return "از "+b+" گرم ممکن، "+a+" گرم به دست آوردی.";}],
[/^At ([\d.,eE+-]+) K the T dS term is ([\d.,eE+-]+) kJ\/mol\. ΔG is approximately zero: the system is at equilibrium\.$/,function(m,a,b){return "در "+a+" کلوین، جمله‌ی T dS برابر "+b+" کیلوژول بر مول است. ΔG تقریباً صفر است؛ سامانه در تعادل قرار دارد.";}], [/^At ([\d.,eE+-]+) K the T dS term is ([\d.,eE+-]+) kJ\/mol\. ΔG is negative, so the reaction is spontaneous in the forward direction\.$/,function(m,a,b){return "در "+a+" کلوین، جمله‌ی T dS برابر "+b+" کیلوژول بر مول است. ΔG منفی است، پس واکنش در جهت رفت خودبه‌خودی است.";}],
[/^At ([\d.,eE+-]+) K the T dS term is ([\d.,eE+-]+) kJ\/mol\. ΔG is positive, so the forward reaction is not spontaneous\.$/,function(m,a,b){return "در "+a+" کلوین، جمله‌ی T dS برابر "+b+" کیلوژول بر مول است. ΔG مثبت است، پس واکنش رفت خودبه‌خودی نیست.";}],
[/^([\d.,eE+-]+) mmol, using ([\d.,eE+-]+) g\/mol\. That is ([\d.,eE+-]+) particles, or ([\d.,eE+-]+) L of ideal gas at 0 C and 1 atm\.$/,function(m,a,b,c,d){return a+" میلی‌مول، با جرم مولی "+b+" گرم بر مول. یعنی "+c+" ذره، یا "+d+" لیتر گاز ایده‌آل در صفر درجه و یک اتمسفر.";}],
[/^Mass of (.+) \(g\)$/,function(m,a){return "جرم "+a+" (g)";}],
[/^Limiting reagent: (.+)\. Products: (.+)\. Left over: (.+)\.$/,function(m,a,b,c){function fl(s){return s==="none"?"هیچ":s.replace(/([\d.,eE+-]+) g of ([^,]+)/g,function(_,n,f){return faNum(n)+" گرم "+f;});}return "واکنش‌دهنده‌ی محدودکننده: "+a+". فرآورده‌ها: "+fl(b)+". باقی‌مانده: "+fl(c)+".";}],
[/^Molar mass ([\d.,eE+-]+) g\/mol\. Percentages add up to 100%\.$/,function(m,a){return "جرم مولی "+a+" گرم بر مول. درصدها روی هم ۱۰۰ می‌شوند.";}],
[/^Mole ratios: (.*)\. Molar mass of the empirical formula: ([\d.,eE+-]+) g\/mol\.$/,function(m,a,b){return "نسبت مول‌ها: "+a+". جرم مولی فرمول تجربی: "+b+" گرم بر مول.";}],
[/^C1 V1 = C2 V2 with a 1:1 reaction\. ([\d.,eE+-]+) mmol of acid or base were neutralised\.$/,function(m,a){return "با رابطه‌ی C1 V1 = C2 V2 و واکنش ۱:۱، مقدار "+a+" میلی‌مول اسید یا باز خنثی شد.";}],
[/^Unknown element: (.+)$/,function(m,a){return "عنصر ناشناخته: "+a;}],
[/^Unexpected character: (.+)$/,function(m,a){return "نویسه‌ی غیرمنتظره: "+a;}],
[/^g of (.+)$/,function(m,a){return "گرم "+a;}],
[/^([\d.,eE+-]+) (.*) equals ([\d.,eE+-]+) (.*)\.$/,function(m,a,b,c,d){return a+" "+b+" برابر است با "+c+" "+d+".";}]
];
var lang="en",btn=document.getElementById("lang-btn"),SKIP={SCRIPT:1,STYLE:1},MEM=new WeakMap();
function faNum(s){return s.split(/(\s+)/).map(function(w){return /[A-Za-z]/.test(w.replace(/\d[\d.,]*[eE][+-]?\d+/g,""))?w:w.replace(/[0-9]/g,function(d){return "۰۱۲۳۴۵۶۷۸۹"[+d];});}).join("");}
function tr(s){var t=s.trim();if(!t)return null;if(Object.prototype.hasOwnProperty.call(FA,t))return FA[t];for(var i=0;i<RULES.length;i++){var m=t.match(RULES[i][0]);if(m)return RULES[i][1].apply(null,m);}return null;}
function doText(node){var v=node.nodeValue;if(!v)return;if(lang==="en"){var rec=MEM.get(node);if(rec&&v.trim()===rec.fa){node.nodeValue=v.replace(rec.fa,rec.en);}return;}var out=tr(v);if(out===null)return;var lead=v.match(/^\s*/)[0],tail=v.match(/\s*$/)[0],fa=faNum(out);MEM.set(node,{en:v.trim(),fa:fa});node.nodeValue=lead+fa+tail;}
function doAttr(el){["placeholder","title","aria-label"].forEach(function(a){var v=el.getAttribute(a);if(!v)return;if(lang==="en"){var o=el.getAttribute("data-en-"+a);if(o!==null&&v===el.getAttribute("data-fa-"+a))el.setAttribute(a,o);return;}var out=tr(v);if(out===null)return;el.setAttribute("data-en-"+a,v);el.setAttribute("data-fa-"+a,faNum(out));el.setAttribute(a,faNum(out));});}
function walk(root){if(root.nodeType===3){doText(root);return;}if(root.nodeType!==1)return;if(SKIP[root.tagName])return;if(root.hasAttribute&&root.hasAttribute("data-nolang"))return;doAttr(root);var kids=root.childNodes;for(var i=0;i<kids.length;i++)walk(kids[i]);}
function setLang(l){lang=l;var fa=(l==="fa");document.documentElement.lang=fa?"fa":"en";document.documentElement.dir=fa?"rtl":"ltr";if(!window.__LANG)document.title=fa?"ابزارهای شیمی":"Chem Tools";if(btn)btn.textContent=fa?"English":"فارسی";walk(document.body);try{localStorage.setItem("chemtools-lang",l);}catch(e){}}
if(btn)btn.addEventListener("click",function(){if(btn.getAttribute("data-href")){location.href=btn.getAttribute("data-href");return;}setLang(lang==="fa"?"en":"fa");});
var saved="en";try{saved=localStorage.getItem("chemtools-lang")||"en";}catch(e){}
if(window.__LANG)saved=window.__LANG;if(saved==="fa")setLang("fa");
var obs=new MutationObserver(function(muts){if(lang!=="fa")return;for(var i=0;i<muts.length;i++){var m=muts[i];if(m.type==="characterData")doText(m.target);else{for(var j=0;j<m.addedNodes.length;j++)walk(m.addedNodes[j]);}}});
obs.observe(document.body,{childList:true,characterData:true,subtree:true});
})();


(function(){
  var cards = Array.prototype.slice.call(document.querySelectorAll("main .card"));
  cards.forEach(function(c){ c.dataset.search = (c.textContent || "").toLowerCase(); });
  var search = document.getElementById("tool-search");
  var noRes = document.getElementById("no-results");

  function applyFilter(){
    var q = (search.value || "").trim().toLowerCase();
    var shown = 0;
    cards.forEach(function(c){
      var hay = (c.dataset.search || "") + " " + (c.textContent || "").toLowerCase();
      var hit = !q || hay.indexOf(q) !== -1;
      c.hidden = !hit;
      if(hit) shown++;
    });
    document.body.classList.toggle("filtering", !!q);
    if(noRes) noRes.style.display = (q && !shown) ? "block" : "none";
  }

  if(search) search.addEventListener("input", applyFilter);

  var top = document.getElementById("to-top");
  function onScroll(){ if(top) top.classList.toggle("show", window.scrollY > 600); }
  window.addEventListener("scroll", onScroll, { passive: true });
  onScroll();
  if(top) top.addEventListener("click", function(){
    window.scrollTo({ top: 0, behavior: "smooth" });
  });
})();


if ("serviceWorker" in navigator) {
  window.addEventListener("load", function () {
    navigator.serviceWorker.register("/sw.js").catch(function () {});
  });
}

(function(){var M={"molar-mass": "molar-mass", "dilution": "dilution", "molarity": "molarity", "ph": "ph", "buffer": "buffer-ph", "gas": "ideal-gas", "beer": "beer-lambert", "halflife": "half-life", "yield": "percent-yield", "gibbs": "gibbs-energy", "moles": "moles", "convert": "unit-converter", "limiting": "limiting-reagent", "percent-comp": "percent-composition", "empirical": "empirical-formula", "titration": "titration", "antoine": "vapor-pressure", "lmtd": "lmtd", "reynolds": "reynolds-number", "balancer": "equation-balancer", "bubble": "bubble-dew-point", "flash": "flash-separation", "nernst": "nernst-equation", "arrhenius": "arrhenius-equation"},h=location.hash.slice(1),p=location.pathname;if(M[h]&&(p==="/"||p==="/fa/"))location.replace((p==="/fa/"?"/fa/":"/")+M[h]+"/");})();
