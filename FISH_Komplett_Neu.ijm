// =====================================================================
// FISH_Komplett_Neu.ijm
// Fiji / ImageJ 1.54t
//
// EIN Makro pro FISH-Faerbung. Ersetzt Metastasen_FISH_Quantifizierung,
// Metastasen_FISH_Koexpression und Metastasen_FISH_RandUndExpression.
//   - Einzelfaerbung (z.B. Tgfa): Marker B abwaehlen
//   - Doppelfaerbung (Esco2+Cdkn3, Robo2+Ndrg1): Marker B aktivieren
//
// Was gemessen wird (alles nur in der Auswertflaeche = Metastase minus
// Nekrose minus Ausschlussbereiche):
//   1. DAPI-Kerne (C1) werden einmal pro Bild segmentiert (Threshold + Watershed),
//      Kerne ausserhalb der eingezeichneten Metastasen werden verworfen.
//   2. FISH-Punkte je Kanal (Find Maxima) werden dem naechstgelegenen Kern
//      zugeordnet (Kernmittelpunkt) -> Punkte pro Kern.
//   3. Pro Metastase: Punkte gesamt / pro Kern, Kerne negativ/niedrig/mittel/hoch,
//      % positiv (>= Mindestzahl Punkte), bei Doppelfaerbung % doppelpositiv.
//   4. Abstand jedes Kerns zum (randkorrigierten) Metastasenrand: 6 Bins
//      (0-50/50-100/100-150/>150 sowie kumulativ 0-100/0-150 um).
//   5. Abstand jedes Kerns zum Rand des Nekrose-Kerns: Schalenprofil
//      (Schalenbreite und Maximalabstand im Dialog).
//   In allen Bins: Kreuztabelle negativ/niedrig/mittel/hoch je Marker, bei
//   Doppelfaerbung zusaetzlich die Zeile "Doppelpositiv".
//   Punkte pro Flaeche: In der ROI-Tabelle (Spalten <Marker>_Punkte_in_Auswertflaeche und
//   <Marker>_Punkte_pro_1000um2) und in der Bin-Tabelle (Bin_Flaeche_um2, Punkte_im_Bin,
//   Punkte_pro_1000um2). Die Punkte werden dabei nach ihrer EIGENEN Position gezaehlt
//   (nicht ueber den naechsten Kern); Punkte in Nekrose/Ausschluss zaehlen nicht.
//
// ROI-Workflow wie in den IF-Makros (Metastase, Nekrose, Ausschluss; ROI-Dateien
// werden geteilt). Zusatzbild <Bild>_ROI_Overlay.png: Merged-Kanal mit leicht
// markierten ROIs (gelb = Metastase, rot = Nekrose, tuerkis = Ausschluss).
//
// Grosse Mosaike: Die Distanzkarten werden bei Bedarf herunterskaliert
// (Zielgroesse im Dialog), die Kern- und Punktzuordnung laeuft in voller
// Aufloesung. Falls Fiji bei grossen Mosaiken den Speicher meldet:
// Edit > Options > Memory & Threads erhoehen und Fiji neu starten.
//
// Ausgabe (Ordner Auswertung_FISH_Neu):
//   Ergebnisse_pro_Zelle_<Name>.txt, Ergebnisse_pro_ROI_<Name>.txt,
//   Ergebnisse_pro_Bin_<Name>.txt, Parameter_<Name>.txt, <Bild>_ROI_Overlay.png
// =====================================================================

requires("1.54t");
setOption("BlackBackground", true);

// ---------- globale Variablen (muessen mit var deklariert sein) ----------
var useComma = false;
var lowMax = 3;
var midMax = 9;
var fixedDapi = 500;
var dapiSigma = 0;
var nucX = newArray(0);
var nucY = newArray(0);
var spX = newArray(0);
var spY = newArray(0);
var ppTotal = 0;
var ppEdge = newArray(0);
var ppNec = newArray(0);

// ---------- Hilfsfunktionen ----------
function fmt(x, dec) {
    s = d2s(x, dec);
    if (useComma) s = replace(s, "\\.", ",");
    return s;
}

function closeID(id) {
    selectImage(id);
    close();
}

function blankMask(w, h) {
    newImage("blank", "8-bit black", w, h, 1);
    return getImageID();
}

function makeRoiMask(roiIdx, w, h) {
    newImage("roiMask", "8-bit black", w, h, 1);
    id = getImageID();
    roiManager("select", roiIdx);
    setColor(255);
    fill();
    run("Select None");
    return id;
}

function orMask(aID, bID) {
    imageCalculator("Max create", aID, bID);
    newID = getImageID();
    closeID(aID);
    closeID(bID);
    return newID;
}

function andMask(aID, bID) {
    imageCalculator("AND create", aID, bID);
    return getImageID();
}

function subMask(aID, bID) {
    imageCalculator("Subtract create", aID, bID);
    return getImageID();
}

function countWhite(id) {
    selectImage(id);
    run("Select None");
    getHistogram(values, counts, 256);
    return counts[255];
}

function distanceToObject(targetID, w, h) {
    selectImage(targetID);
    run("Select None");
    run("Duplicate...", "title=invTarget");
    invID = getImageID();
    run("Invert");
    run("Options...", "iterations=1 count=1 black edm=32-bit");
    run("Distance Map");
    edmID = getImageID();
    distID = edmID;
    if (edmID != invID) {
        selectImage(invID);
        close();
    }
    return distID;
}

// Zusatzbild: Merged-Kanal (alle Kanaele) mit leicht markierten, von Hand eingezeichneten ROIs
// (gelb = Metastase, rot = Nekrose, tuerkis = Ausschluss).
// Arbeitet auf einer KOPIE des Bildes und schliesst nur Bilder, die es selbst erzeugt hat.
function saveRoiOverlay(origID, nRoiTotal, outPath, nChan) {
    if (nRoiTotal == 0) return 0;
    selectImage(origID);
    run("Select None");
    ow = getWidth();
    oh = getHeight();
    lw = maxOf(2, round(maxOf(ow, oh) / 700));
    if (nChan > 1) {
        for (c = 1; c <= nChan; c++) {
            Stack.setChannel(c);
            run("Enhance Contrast", "saturated=0.35");
        }
    }
    selectImage(origID);
    run("Duplicate...", "title=ovTmp duplicate");
    tmpID = getImageID();
    if (nChan > 1) Stack.setDisplayMode("composite");
    run("RGB Color");
    rgbID = getImageID();
    if (rgbID != tmpID) {
        selectImage(tmpID);
        close();
    }

    run("Line Width...", "line=" + lw);
    for (i = 0; i < nRoiTotal; i++) {
        selectImage(rgbID);
        roiManager("select", i);
        rn = Roi.getName();
        if (startsWith(rn, "Nekrose_")) {
            setForegroundColor(255, 48, 48);
        } else if (startsWith(rn, "Ausschluss_")) {
            setForegroundColor(0, 255, 255);
        } else {
            setForegroundColor(255, 255, 0);
        }
        run("Draw", "slice");
    }
    selectImage(rgbID);
    run("Select None");

    if (ow > 4000) {
        f = 4000 / ow;
        run("Scale...", "x=" + f + " y=" + f + " interpolation=Bilinear average create");
        smallID = getImageID();
        selectImage(rgbID);
        close();
        rgbID = smallID;
    }
    selectImage(rgbID);
    saveAs("PNG", outPath);
    selectImage(rgbID);
    close();
    selectImage(origID);
    run("Select None");
    return 0;
}


function drawRois(origID, imgName) {
    metaCount = 0;
    continueDrawing = true;
    while (continueDrawing) {
        selectImage(origID);
        run("Select None");
        setTool("freehand");
        waitForUser("Metastase " + (metaCount + 1) + " einzeichnen: " + imgName,
            "Metastase mit dem Freihand-Werkzeug umranden, dann OK.\n" +
            "(NICHT mit T bestaetigen - das macht das Makro.)\n\n" +
            "Keine (weitere) auswertbare Metastase -> ohne Auswahl auf OK klicken.");
        if (selectionType() == -1) {
            continueDrawing = false;
        } else {
            roiManager("add");
            idx = roiManager("count") - 1;
            roiManager("select", idx);
            roiManager("rename", "Meta_" + (metaCount + 1));
            selectImage(origID);
            run("Select None");

            if (getBoolean("Enthaelt Metastase " + (metaCount + 1) + " einen nekrotischen Kern, den du einzeichnen moechtest?")) {
                selectImage(origID);
                setTool("freehand");
                waitForUser("Nekrose einzeichnen: Metastase " + (metaCount + 1),
                    "Nekrotischen Kernbereich umranden, dann OK.");
                if (selectionType() != -1) {
                    roiManager("add");
                    idxN = roiManager("count") - 1;
                    roiManager("select", idxN);
                    roiManager("rename", "Nekrose_" + (metaCount + 1));
                    selectImage(origID);
                    run("Select None");
                }
            }

            if (getBoolean("Artefakt-Ausschlussbereiche fuer Metastase " + (metaCount + 1) + " einzeichnen (z.B. einzelne stark gefaerbte Zellen)?")) {
                exclCount = 0;
                more = true;
                while (more) {
                    selectImage(origID);
                    setTool("freehand");
                    waitForUser("Ausschlussbereich " + (exclCount + 1) + " einzeichnen",
                        "Bereich umranden, der von der Quantifizierung ausgeschlossen werden soll, dann OK.");
                    if (selectionType() != -1) {
                        roiManager("add");
                        idxE = roiManager("count") - 1;
                        roiManager("select", idxE);
                        roiManager("rename", "Ausschluss_" + (metaCount + 1) + "_" + (exclCount + 1));
                        exclCount++;
                        selectImage(origID);
                        run("Select None");
                    }
                    more = getBoolean("Weiteren Ausschlussbereich einzeichnen?");
                }
            }

            metaCount++;
            continueDrawing = getBoolean("Weitere Metastase in diesem Bild einzeichnen?");
        }
    }
}

// Maske einer ROI auf der (ggf. herunterskalierten) Canvas dw x dh
function makeRoiMaskDS(roiIdx, w, h, dw, dh) {
    id = makeRoiMask(roiIdx, w, h);
    if (dw == w && dh == h) return id;
    selectImage(id);
    run("Scale...", "x=- y=- width=" + dw + " height=" + dh + " interpolation=None create");
    sid = getImageID();
    selectImage(id);
    close();
    return sid;
}

// Randkorrigierte 32-bit-Distanzkarte (Pixel der Canvas dw x dh) zum Rand der Maske maskID
function buildEdgeDistance(maskID, w, h, padPx) {

    selectImage(maskID);
    run("Select None");
    run("Duplicate...", "title=maskTmp");

    makeRectangle(0, 0, 1, h);
    run("Duplicate...", "title=leftCol");
    run("Size...", "width=" + padPx + " height=" + h + " depth=1 interpolation=None");

    selectWindow("maskTmp");
    makeRectangle(w - 1, 0, 1, h);
    run("Duplicate...", "title=rightCol");
    run("Size...", "width=" + padPx + " height=" + h + " depth=1 interpolation=None");

    newImage("xPadded", "8-bit black", w + 2 * padPx, h, 1);
    selectWindow("leftCol"); run("Select All"); run("Copy");
    selectWindow("xPadded"); makeRectangle(0, 0, padPx, h); run("Paste");
    selectWindow("maskTmp"); run("Select All"); run("Copy");
    selectWindow("xPadded"); makeRectangle(padPx, 0, w, h); run("Paste");
    selectWindow("rightCol"); run("Select All"); run("Copy");
    selectWindow("xPadded"); makeRectangle(padPx + w, 0, padPx, h); run("Paste");
    run("Select None");
    close("leftCol");
    close("rightCol");
    close("maskTmp");

    wx = w + 2 * padPx;
    selectWindow("xPadded");
    makeRectangle(0, 0, wx, 1);
    run("Duplicate...", "title=topRow");
    run("Size...", "width=" + wx + " height=" + padPx + " depth=1 interpolation=None");

    selectWindow("xPadded");
    makeRectangle(0, h - 1, wx, 1);
    run("Duplicate...", "title=botRow");
    run("Size...", "width=" + wx + " height=" + padPx + " depth=1 interpolation=None");

    newImage("paddedMask", "8-bit black", wx, h + 2 * padPx, 1);
    selectWindow("topRow"); run("Select All"); run("Copy");
    selectWindow("paddedMask"); makeRectangle(0, 0, wx, padPx); run("Paste");
    selectWindow("xPadded"); run("Select All"); run("Copy");
    selectWindow("paddedMask"); makeRectangle(0, padPx, wx, h); run("Paste");
    selectWindow("botRow"); run("Select All"); run("Copy");
    selectWindow("paddedMask"); makeRectangle(0, padPx + h, wx, padPx); run("Paste");
    run("Select None");
    close("topRow");
    close("botRow");
    close("xPadded");

    selectWindow("paddedMask");
    maskPadID = getImageID();
    run("Options...", "iterations=1 count=1 black edm=32-bit");
    run("Distance Map");
    edmID = getImageID();

    makeRectangle(padPx, padPx, w, h);
    run("Duplicate...", "title=distCrop");
    distID = getImageID();

    selectImage(edmID);
    close();
    if (edmID != maskPadID) {
        selectImage(maskPadID);
        close();
    }
    return distID;
}

// Klassenindex: 0 = negativ, 1 = niedrig, 2 = mittel, 3 = hoch
function classIndex(n) {
    if (n <= 0) return 0;
    if (n <= lowMax) return 1;
    if (n <= midMax) return 2;
    return 3;
}

// Ordnet jeden Punkt (sx, sy) dem naechstgelegenen Kern (nx, ny) zu; Gitter-Suche (schnell).
function assignSpotsGrid(sx, sy, nx, ny, nNuc, G, w, h) {
    cnt = newArray(nNuc);
    if (nNuc == 0) return cnt;
    nGx = floor(w / G) + 1;
    nGy = floor(h / G) + 1;
    nCells = nGx * nGy;
    cid = newArray(nNuc);
    cellCount = newArray(nCells);
    for (k = 0; k < nNuc; k++) {
        gx = floor(nx[k] / G);
        gy = floor(ny[k] / G);
        cid[k] = gx + gy * nGx;
        cellCount[cid[k]] = cellCount[cid[k]] + 1;
    }
    cellStart = newArray(nCells + 1);
    for (c = 0; c < nCells; c++) cellStart[c + 1] = cellStart[c] + cellCount[c];
    order = Array.rankPositions(cid);
    maxRing = maxOf(nGx, nGy);
    for (s = 0; s < sx.length; s++) {
        gx = floor(sx[s] / G);
        gy = floor(sy[s] / G);
        best = -1;
        bestD = 1e30;
        ring = 0;
        done = false;
        while (!done) {
            for (dy = -ring; dy <= ring; dy++) {
                yy = gy + dy;
                if (yy >= 0 && yy < nGy) {
                    for (dx = -ring; dx <= ring; dx++) {
                        xx = gx + dx;
                        if (xx >= 0 && xx < nGx) {
                            if (abs(dx) == ring || abs(dy) == ring) {
                                cc = xx + yy * nGx;
                                for (q = cellStart[cc]; q < cellStart[cc + 1]; q++) {
                                    k = order[q];
                                    ddx = sx[s] - nx[k];
                                    ddy = sy[s] - ny[k];
                                    d = ddx * ddx + ddy * ddy;
                                    if (d < bestD) {
                                        bestD = d;
                                        best = k;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if (best >= 0 && bestD <= (ring * G) * (ring * G)) done = true;
            ring++;
            if (ring > maxRing) done = true;
        }
        if (best >= 0) cnt[best] = cnt[best] + 1;
    }
    return cnt;
}

// Kerne einmal pro Bild segmentieren (nur im Bereich der Metastasen-Vereinigung unionID);
// Mittelpunkte in Pixeln landen in nucX / nucY, Rueckgabe = Anzahl
function segmentNuclei(dapiID, unionID, method, minPx, maxPx, circ) {
    selectImage(dapiID);
    run("Select None");
    run("Duplicate...", "title=DAPI_dup");
    dupID = getImageID();
    run("Set Scale...", "distance=0 known=0 unit=pixel");
    if (dapiSigma > 0) run("Gaussian Blur...", "sigma=" + dapiSigma);
    if (method == "Fester Wert") {
        setThreshold(fixedDapi, 1e9);
    } else {
        selectImage(unionID);
        run("Create Selection");
        selectImage(dupID);
        run("Restore Selection");
        setAutoThreshold(method + " dark");
        run("Select None");
    }
    run("Convert to Mask");
    run("Watershed");
    selectImage(unionID);
    run("Create Selection");
    selectImage(dupID);
    run("Restore Selection");
    run("Set Measurements...", "area centroid redirect=None decimal=3");
    run("Clear Results");
    run("Analyze Particles...", "size=" + minPx + "-" + maxPx + " pixel circularity=" + circ + "-1.00 show=Nothing display clear");
    n = nResults;
    nucX = newArray(0);
    nucY = newArray(0);
    if (n > 0) {
        nucX = Table.getColumn("X");
        nucY = Table.getColumn("Y");
    }
    run("Select None");
    selectImage(dupID);
    close();
    run("Clear Results");
    return n;
}

// FISH-Punkte (lokale Maxima) im Bereich unionID finden; Koordinaten in Pixeln in spX / spY
function detectSpots(chID, unionID, tol) {
    selectImage(unionID);
    run("Create Selection");
    selectImage(chID);
    run("Restore Selection");
    run("Clear Results");
    run("Find Maxima...", "prominence=" + tol + " output=List");
    n = nResults;
    spX = newArray(0);
    spY = newArray(0);
    if (n > 0) {
        spX = Table.getColumn("X");
        spY = Table.getColumn("Y");
    }
    run("Select None");
    run("Clear Results");
    return n;
}

// Eine Zeile der Bin-Tabelle fuer einen Marker (Kreuztabelle der Klassen)
function classRow(imgName, roiNr, ref, binLabel, lo, hiText, chName, n0, n1, n2, n3, touchText, binArea, nPunkte) {
    nTot = n0 + n1 + n2 + n3;
    nPos = n1 + n2 + n3;
    p0 = 0; p1 = 0; p2 = 0; p3 = 0; pPos = 0;
    if (nTot > 0) {
        p0 = 100 * n0 / nTot;
        p1 = 100 * n1 / nTot;
        p2 = 100 * n2 / nTot;
        p3 = 100 * n3 / nTot;
        pPos = 100 * nPos / nTot;
    }
    perK = 0;
    if (binArea > 0) perK = nPunkte / (binArea / 1000);
    return imgName + "\t" + roiNr + "\t" + ref + "\t" + binLabel + "\t" + lo + "\t" + hiText + "\t" + chName
         + "\t" + nTot + "\t" + n0 + "\t" + n1 + "\t" + n2 + "\t" + n3 + "\t" + nPos
         + "\t" + fmt(p0, 3) + "\t" + fmt(p1, 3) + "\t" + fmt(p2, 3) + "\t" + fmt(p3, 3) + "\t" + fmt(pPos, 3)
         + "\t" + touchText + "\t" + fmt(binArea, 1) + "\t" + nPunkte + "\t" + fmt(perK, 4) + "\n";
}

// Zeile der Bin-Tabelle fuer Doppelpositiv (Klassenspalten nicht anwendbar)
function dpRow(imgName, roiNr, ref, binLabel, lo, hiText, nTot, nDPc, touchText, binArea) {
    pNeg = 0;
    pPos = 0;
    if (nTot > 0) {
        pNeg = 100 * (nTot - nDPc) / nTot;
        pPos = 100 * nDPc / nTot;
    }
    return imgName + "\t" + roiNr + "\t" + ref + "\t" + binLabel + "\t" + lo + "\t" + hiText + "\tDoppelpositiv"
         + "\t" + nTot + "\t" + (nTot - nDPc) + "\t-\t-\t-\t" + nDPc
         + "\t" + fmt(pNeg, 3) + "\t-\t-\t-\t" + fmt(pPos, 3)
         + "\t" + touchText + "\t" + fmt(binArea, 1) + "\t-\t-\n";
}

// Maske der Pixel mit Distanzwert in [loPx, hiPx) (hiPx < 0 = unbegrenzt)
function rangeMask(distID, loPx, hiPx) {
    selectImage(distID);
    run("Select None");
    run("Duplicate...", "title=rng");
    if (hiPx < 0) {
        setThreshold(loPx, 1e9);
    } else {
        setThreshold(loPx, hiPx - 0.0001);
    }
    run("Convert to Mask");
    return getImageID();
}

// Liest den Pixelwert des (ggf. herunterskalierten) Bildes imgID an allen Punktpositionen (sx, sy; Pixel des Originalbildes)
function sampleAtPoints(imgID, sx, sy, fx, fy, dw, dh) {
    n = sx.length;
    vals = newArray(n);
    if (n == 0) return vals;
    selectImage(imgID);
    for (i = 0; i < n; i++) {
        px = minOf(dw - 1, floor(sx[i] / fx));
        py = minOf(dh - 1, floor(sy[i] / fy));
        vals[i] = getPixel(px, py);
    }
    return vals;
}

// Zaehlt FISH-Punkte nach ihrer EIGENEN Position: in der Auswertflaeche (nicht in Nekrose/Ausschluss),
// sowie je Rand-Bin und je Nekrose-Schale. Ergebnisse in ppTotal, ppEdge, ppNec.
function punctaPass(sx, sy, labArr, metaLab, exclID, edgeID, necID, fx, fy, dw, dh, pxD, edgeLow, edgeHigh, nEdge, shellW, nShell) {
    n = sx.length;
    ppTotal = 0;
    ppEdge = newArray(nEdge);
    ppNec = newArray(nShell + 1);
    if (n == 0) return 0;
    exv = sampleAtPoints(exclID, sx, sy, fx, fy, dw, dh);
    ev = newArray(0);
    if (edgeID != -1) ev = sampleAtPoints(edgeID, sx, sy, fx, fy, dw, dh);
    nv = newArray(0);
    if (necID != -1) nv = sampleAtPoints(necID, sx, sy, fx, fy, dw, dh);
    for (i = 0; i < n; i++) {
        if (labArr[i] == metaLab && exv[i] == 0) {
            ppTotal++;
            if (edgeID != -1) {
                dEdge = ev[i] * pxD;
                for (b = 0; b < nEdge; b++) {
                    inBin = (dEdge >= edgeLow[b]);
                    if (edgeHigh[b] >= 0) inBin = inBin && (dEdge < edgeHigh[b]);
                    if (inBin) ppEdge[b] = ppEdge[b] + 1;
                }
            }
            if (necID != -1) {
                kS = floor(nv[i] * pxD / shellW);
                if (kS > nShell) kS = nShell;
                ppNec[kS] = ppNec[kS] + 1;
            }
        }
    }
    return 0;
}

// ---------- Einstellungen ----------
inDir  = getDirectory("Ordner mit den .nd2-Dateien waehlen");
outDir = inDir + "Auswertung_FISH_Neu" + File.separator;
File.makeDirectory(outDir);

nucModes = newArray("Otsu", "Triangle", "Li", "Huang", "MaxEntropy", "RenyiEntropy", "Yen", "Moments", "IsoData", "Mean", "Default", "Fester Wert");

Dialog.create("FISH komplett (Punkte, Klassen, Koexpression, Rand-/Nekroseabstand)");
Dialog.addString("Bezeichnung dieser Auswertung (z.B. Esco2_Cdkn3):", "FISH");
Dialog.addString("Name Marker A (C2):", "MarkerA");
Dialog.addCheckbox("Zweiten Marker (C3) mit auswerten (Doppelfaerbung)?", false);
Dialog.addString("Name Marker B (C3, falls aktiviert):", "MarkerB");
Dialog.addMessage("--- DAPI-Kernsegmentierung (C1) ---");
Dialog.addChoice("Schwellenwert-Methode fuer Kerne:", nucModes, "Otsu");
Dialog.addNumber("Minimale Kerngroesse (um2):", 15);
Dialog.addNumber("Maximale Kerngroesse (um2):", 300);
Dialog.addNumber("Minimale Rundheit (0-1):", 0.30);
Dialog.addNumber("Fester DAPI-Schwellenwert (nur wenn Methode = Fester Wert, Rohwerte):", 500);
Dialog.addNumber("DAPI-Gauss-Weichzeichnung vor dem Threshold (sigma in Pixel, 0 = aus):", 0);
Dialog.addMessage("--- FISH-Punkte (Find Maxima) und Klassen ---");
Dialog.addNumber("Prominence Marker A:", 50);
Dialog.addNumber("Prominence Marker B:", 50);
Dialog.addNumber("Mindestzahl Punkte pro Kern fuer 'positiv':", 1);
Dialog.addNumber("Obergrenze 'niedrig' (Punkte/Kern):", 3);
Dialog.addNumber("Obergrenze 'mittel' (Punkte/Kern):", 9);
Dialog.addMessage("--- Abstandsanalyse ---");
Dialog.addCheckbox("Abstand zum Metastasenrand (6 Bins)", true);
Dialog.addCheckbox("Abstand zum Nekrose-Rand (Schalenprofil, nur Metastasen mit Nekrose-ROI)", true);
Dialog.addNumber("Schalenbreite (um):", 50);
Dialog.addNumber("Maximaler Abstand des Schalenprofils (um):", 500);
Dialog.addNumber("Zielgroesse der Distanzkarten (Megapixel; groessere Bilder werden herunterskaliert):", 4);
Dialog.addMessage("--- Ausgabe ---");
Dialog.addCheckbox("Dezimaltrennzeichen Komma statt Punkt (fuer direkten Excel-Import)", false);
Dialog.addCheckbox("Gespeicherte ROIs wiederverwenden (falls vorhanden)", true);
Dialog.show();

label     = Dialog.getString();
nameA     = Dialog.getString();
nameB     = Dialog.getString();
minUm2    = Dialog.getNumber();
maxUm2    = Dialog.getNumber();
minCirc   = Dialog.getNumber();
fixedDapi = Dialog.getNumber();
dapiSigma = Dialog.getNumber();
tolA      = Dialog.getNumber();
tolB      = Dialog.getNumber();
posThresh = Dialog.getNumber();
lowMax    = Dialog.getNumber();
midMax    = Dialog.getNumber();
shellW    = Dialog.getNumber();
maxDist   = Dialog.getNumber();
dsTargetMP = Dialog.getNumber();
nucMethod = Dialog.getChoice();
useB      = Dialog.getCheckbox();
doEdge    = Dialog.getCheckbox();
doNec     = Dialog.getCheckbox();
useComma  = Dialog.getCheckbox();
reuseROIs = Dialog.getCheckbox();

getDateAndTime(yr, mo, dow, dom, hr, mi, sc, ms);
paramText = "Auswertung: " + label + "\n"
          + "Datum: " + dom + "." + (mo + 1) + "." + yr + " " + hr + ":" + mi + "\n"
          + "Makro: FISH_Komplett_Neu.ijm\n"
          + "Ordner: " + inDir + "\n"
          + "Marker A (C2): " + nameA + ", Prominence " + tolA + "\n"
          + "Marker B (C3): " + useB + " " + nameB + ", Prominence " + tolB + "\n"
          + "Kerne: " + nucMethod + " (fester DAPI-Wert " + fixedDapi + ", Gauss sigma " + dapiSigma + "), Groesse " + minUm2 + "-" + maxUm2 + " um2, Rundheit >= " + minCirc + "\n"
          + "positiv ab Punkten/Kern: " + posThresh + "; Klassen: niedrig <= " + lowMax + ", mittel <= " + midMax + ", sonst hoch\n"
          + "Abstand Metastasenrand: " + doEdge + "; Abstand Nekroserand: " + doNec + " (Schalenbreite " + shellW + " um, max " + maxDist + " um)\n"
          + "Distanzkarten-Zielgroesse (Megapixel): " + dsTargetMP + "\n";
File.saveString(paramText, outDir + "Parameter_" + label + ".txt");

allFiles = getFileList(inDir);
files = newArray(0);
for (i = 0; i < allFiles.length; i++) {
    if (endsWith(toLowerCase(allFiles[i]), ".nd2"))
        files = Array.concat(files, allFiles[i]);
}
if (files.length == 0) exit("Keine .nd2-Dateien im gewaehlten Ordner gefunden.");

// ---------- Tabellen-Header ----------
hdrCell = "Bild\tROI_Nr\tZell_Nr\tX_px\tY_px\tAusgeschlossen\tDistanz_Metastasenrand_um\tDistanz_Nekroserand_um"
        + "\t" + nameA + "_Punkte\t" + nameA + "_Klasse";
if (useB) hdrCell = hdrCell + "\t" + nameB + "_Punkte\t" + nameB + "_Klasse";
hdrCell = hdrCell + "\n";

hdrRoi = "Bild\tROI_Nr\tMetastase_Flaeche_um2\tAusgeschlossen_Flaeche_um2\tAuswertflaeche_um2\tKerne_gesamt\tKerne_ausgeschlossen\tKerndichte_pro_mm2"
       + "\t" + nameA + "_Punkte_gesamt\t" + nameA + "_Punkte_pro_Kern\t" + nameA + "_negativ\t" + nameA + "_niedrig\t" + nameA + "_mittel\t" + nameA + "_hoch\t" + nameA + "_Prozent_positiv";
if (useB) {
    hdrRoi = hdrRoi + "\t" + nameB + "_Punkte_gesamt\t" + nameB + "_Punkte_pro_Kern\t" + nameB + "_negativ\t" + nameB + "_niedrig\t" + nameB + "_mittel\t" + nameB + "_hoch\t" + nameB + "_Prozent_positiv"
           + "\tDoppelpositiv\tProzent_Doppelpositiv\tNur_" + nameA + "\tNur_" + nameB + "\tNegativ_beide";
}
hdrRoi = hdrRoi + "\t" + nameA + "_Punkte_in_Auswertflaeche\t" + nameA + "_Punkte_pro_1000um2";
if (useB) hdrRoi = hdrRoi + "\t" + nameB + "_Punkte_in_Auswertflaeche\t" + nameB + "_Punkte_pro_1000um2";
hdrRoi = hdrRoi + "\n";

hdrBin = "Bild\tROI_Nr\tReferenz\tBin\tVon_um\tBis_um\tKanal\tN_gesamt\tN_negativ\tN_niedrig\tN_mittel\tN_hoch\tN_positiv"
       + "\tProzent_negativ\tProzent_niedrig\tProzent_mittel\tProzent_hoch\tProzent_positiv\tNekrose_beruehrt_Bildrand\tBin_Flaeche_um2\tPunkte_im_Bin\tPunkte_pro_1000um2\n";

cellPath = outDir + "Ergebnisse_pro_Zelle_" + label + ".txt";
File.saveString(hdrCell, cellPath);
outRoi = hdrRoi;
outBin = hdrBin;

edgeNames = newArray("0-50um", "50-100um", "100-150um", ">150um", "0-100um", "0-150um");
edgeLow   = newArray(0, 50, 100, 150, 0, 0);
edgeHigh  = newArray(50, 100, 150, -1, 100, 150);
nEdge = edgeNames.length;
nShell = floor(maxDist / shellW);
nShellBins = nShell + 1;
classNames = newArray("negativ", "niedrig", "mittel", "hoch");

run("Close All");
roiManager("reset");
run("ROI Manager...");

// =====================================================================
// Hauptschleife ueber alle Bilder
// =====================================================================
for (f = 0; f < files.length; f++) {
    name = files[f];
    baseName = substring(name, 0, lastIndexOf(name, "."));
    print("(" + (f + 1) + "/" + files.length + ") " + name);

    run("Bio-Formats Importer", "open=[" + inDir + name + "] color_mode=Composite view=Hyperstack stack_order=XYCZT");
    origID = getImageID();
    getDimensions(w, h, nC, nZ, nT);
    getPixelSize(pxUnit, pixelW, pixelH, pixelD);

    if (nC < 2 || (useB && nC < 3)) {
        print("   -> uebersprungen: Bild hat nur " + nC + " Kanaele (benoetigt " + (2 + useB) + ").");
        run("Close All");
        continue;
    }
    hasB = useB;

    if (nZ > 1) {
        run("Z Project...", "projection=[Max Intensity]");
        zID = getImageID();
        selectImage(origID);
        close();
        origID = zID;
        print("   -> Z-Stack erkannt, Max-Projektion erstellt.");
    }
    if (nC > 1) Stack.setDisplayMode("composite");
    print("   -> " + w + " x " + h + " Pixel, Pixelgroesse: " + pixelW + " " + pxUnit);

    // ---------- ROIs ----------
    roiPath = outDir + baseName + "_ROIs.zip";
    roiManager("reset");
    if (reuseROIs && File.exists(roiPath)) {
        roiManager("open", roiPath);
        print("   -> gespeicherte ROIs geladen.");
    } else {
        drawRois(origID, name);
        if (roiManager("count") > 0) roiManager("save", roiPath);
    }

    nTotal = roiManager("count");
    metaIdx = newArray(0);
    necIdx = newArray(0);
    metaSuf = newArray(0);
    selectImage(origID);
    for (i = 0; i < nTotal; i++) {
        roiManager("select", i);
        rname = Roi.getName();
        if (startsWith(rname, "Meta_")) {
            suffix = substring(rname, lengthOf("Meta_"));
            necFound = -1;
            for (j = 0; j < nTotal; j++) {
                roiManager("select", j);
                if (Roi.getName() == "Nekrose_" + suffix) necFound = j;
            }
            metaIdx = Array.concat(metaIdx, i);
            necIdx = Array.concat(necIdx, necFound);
            metaSuf = Array.concat(metaSuf, suffix);
        }
    }
    run("Select None");
    saveRoiOverlay(origID, nTotal, outDir + baseName + "_ROI_Overlay.png", nC);
    nRois = metaIdx.length;
    if (nRois == 0) {
        print("   -> keine Metastasen-ROI, Bild uebersprungen.");
        run("Close All");
        continue;
    }

    // ---------- Kanaele ----------
    selectImage(origID);
    run("Select None");
    run("Duplicate...", "title=C1_DAPI duplicate channels=1");
    dapiID = getImageID();

    selectImage(origID);
    run("Select None");
    run("Duplicate...", "title=C2_A duplicate channels=2");
    c2ID = getImageID();
    run("Set Scale...", "distance=0 known=0 unit=pixel");

    c3ID = -1;
    if (hasB) {
        selectImage(origID);
        run("Select None");
        run("Duplicate...", "title=C3_B duplicate channels=3");
        c3ID = getImageID();
        run("Set Scale...", "distance=0 known=0 unit=pixel");
    }

    // ---------- Aufloesung der Distanzkarten ----------
    mp = w * h / 1000000;
    ds = 1;
    if (mp > dsTargetMP) ds = Math.ceil(sqrt(mp / dsTargetMP));
    dw = floor(w / ds);
    dh = floor(h / ds);
    fx = w / dw;
    fy = h / dh;
    pxD = pixelW * fx;
    padPx = round(150 / pxD) + 10;
    if (ds > 1) print("   -> Distanzkarten bei " + dw + " x " + dh + " Pixel (Faktor " + d2s(fx, 2) + ")");

    // ---------- Vereinigung aller Metastasen (voll) und Label-Bild (klein) ----------
    unionID = blankMask(w, h);
    labID = blankMask(dw, dh);
    for (m = 0; m < nRois; m++) {
        mk = makeRoiMask(metaIdx[m], w, h);
        selectImage(mk);
        run("Select None");
        run("Duplicate...", "title=mkCopy");
        mkc = getImageID();
        unionID = orMask(unionID, mk);
        sm = mkc;
        if (dw != w || dh != h) {
            selectImage(mkc);
            run("Scale...", "x=- y=- width=" + dw + " height=" + dh + " interpolation=None create");
            sm = getImageID();
            closeID(mkc);
        }
        selectImage(sm);
        run("Divide...", "value=255");
        run("Multiply...", "value=" + (m + 1));
        imageCalculator("Max", labID, sm);
        closeID(sm);
    }

    // ---------- Kerne (einmal pro Bild) ----------
    minPx = round(minUm2 / (pixelW * pixelH));
    maxPx = round(maxUm2 / (pixelW * pixelH));
    nAll = segmentNuclei(dapiID, unionID, nucMethod, minPx, maxPx, minCirc);
    ax = Array.copy(nucX);
    ay = Array.copy(nucY);

    keepX = newArray(nAll);
    keepY = newArray(nAll);
    keepMeta = newArray(nAll);
    nKeep = 0;
    selectImage(labID);
    for (k = 0; k < nAll; k++) {
        px = minOf(dw - 1, floor(ax[k] / fx));
        py = minOf(dh - 1, floor(ay[k] / fy));
        lab = getPixel(px, py);
        if (lab > 0) {
            keepX[nKeep] = ax[k];
            keepY[nKeep] = ay[k];
            keepMeta[nKeep] = lab;
            nKeep++;
        }
    }
    print("   -> " + nKeep + " Kerne in den Metastasen");

    // ---------- FISH-Punkte je Kanal, Zuordnung zum naechsten Kern ----------
    nSpA = detectSpots(c2ID, unionID, tolA);
    spAX = Array.copy(spX);
    spAY = Array.copy(spY);
    cntA = assignSpotsGrid(spX, spY, keepX, keepY, nKeep, 100, w, h);
    print("   -> " + nameA + ": " + nSpA + " Punkte");
    cntB = newArray(nKeep);
    spBX = newArray(0);
    spBY = newArray(0);
    if (hasB) {
        nSpB = detectSpots(c3ID, unionID, tolB);
        spBX = Array.copy(spX);
        spBY = Array.copy(spY);
        cntB = assignSpotsGrid(spX, spY, keepX, keepY, nKeep, 100, w, h);
        print("   -> " + nameB + ": " + nSpB + " Punkte");
    }
    closeID(unionID);
    labA = sampleAtPoints(labID, spAX, spAY, fx, fy, dw, dh);
    labB = newArray(0);
    if (hasB) labB = sampleAtPoints(labID, spBX, spBY, fx, fy, dw, dh);

    // ---------- Auswertung pro Metastase ----------
    chunk = "";
    chunkN = 0;
    for (m = 0; m < nRois; m++) {
        r = metaIdx[m];
        necR = necIdx[m];
        suffix = metaSuf[m];

        // Ausgeschlossene Bereiche (Nekrose + Ausschluss) und Metastasenmaske, klein
        exclS = blankMask(dw, dh);
        necTouches = "nein";
        if (necR >= 0) {
            nm = makeRoiMaskDS(necR, w, h, dw, dh);
            exclS = orMask(exclS, nm);
            selectImage(dapiID);
            roiManager("select", necR);
            getSelectionBounds(nbx, nby, nbw, nbh);
            run("Select None");
            if (nbx <= 0 || nby <= 0 || (nbx + nbw) >= w || (nby + nbh) >= h) necTouches = "ja";
        }
        for (j = 0; j < nTotal; j++) {
            selectImage(dapiID);
            roiManager("select", j);
            if (startsWith(Roi.getName(), "Ausschluss_" + suffix + "_")) {
                em = makeRoiMaskDS(j, w, h, dw, dh);
                exclS = orMask(exclS, em);
            }
        }
        selectImage(dapiID);
        run("Select None");

        metaS = makeRoiMaskDS(r, w, h, dw, dh);
        validS = subMask(metaS, exclS);
        metaArea = countWhite(metaS) * pxD * pxD;
        validArea = countWhite(validS) * pxD * pxD;

        edgeID = -1;
        if (doEdge) edgeID = buildEdgeDistance(metaS, dw, dh, padPx);
        closeID(metaS);

        necDistID = -1;
        if (doNec && necR >= 0) {
            tgt = makeRoiMaskDS(necR, w, h, dw, dh);
            necDistID = distanceToObject(tgt, dw, dh);
            closeID(tgt);
        }

        // Flaeche pro Bin / Schale (Auswertflaeche, aus den Distanzkarten)
        edgeAreaArr = newArray(nEdge);
        if (doEdge) {
            for (b = 0; b < nEdge; b++) {
                rngID = rangeMask(edgeID, edgeLow[b] / pxD, edgeHigh[b] / pxD);
                regID = andMask(rngID, validS);
                closeID(rngID);
                edgeAreaArr[b] = countWhite(regID) * pxD * pxD;
                closeID(regID);
            }
        }
        necAreaArr = newArray(nShellBins);
        if (necDistID != -1) {
            for (k = 0; k <= nShell; k++) {
                hiPx = (k + 1) * shellW / pxD;
                if (k == nShell) hiPx = -1;
                rngID = rangeMask(necDistID, k * shellW / pxD, hiPx);
                regID = andMask(rngID, validS);
                closeID(rngID);
                necAreaArr[k] = countWhite(regID) * pxD * pxD;
                closeID(regID);
            }
        }
        closeID(validS);

        // Zaehler
        nNuc = 0; nExcl = 0; sumA = 0; sumB = 0;
        clsA = newArray(4);
        clsB = newArray(4);
        nDP = 0; onlyA = 0; onlyB = 0; negBoth = 0;
        edgeClsA = newArray(nEdge * 4);
        edgeClsB = newArray(nEdge * 4);
        edgeTot = newArray(nEdge);
        edgeDP = newArray(nEdge);
        necClsA = newArray(nShellBins * 4);
        necClsB = newArray(nShellBins * 4);
        necTot = newArray(nShellBins);
        necDP = newArray(nShellBins);
        cellNr = 0;

        for (k = 0; k < nKeep; k++) {
            if (keepMeta[k] == m + 1) {
                dpx = minOf(dw - 1, floor(keepX[k] / fx));
                dpy = minOf(dh - 1, floor(keepY[k] / fy));

                selectImage(exclS);
                isExcl = getPixel(dpx, dpy) > 0;

                dEdge = -1;
                edgeText = "-";
                if (doEdge) {
                    selectImage(edgeID);
                    dEdge = getPixel(dpx, dpy) * pxD;
                    edgeText = fmt(dEdge, 3);
                }
                dNec = -1;
                necText = "-";
                if (necDistID != -1) {
                    selectImage(necDistID);
                    dNec = getPixel(dpx, dpy) * pxD;
                    necText = fmt(dNec, 3);
                }

                nA = cntA[k];
                nB = cntB[k];
                iA = classIndex(nA);
                iB = classIndex(nB);
                posA = (nA >= posThresh);
                posB = (nB >= posThresh);

                cellNr++;
                exclText = "nein";
                if (isExcl) exclText = "ja";
                cellLine = name + "\t" + (m + 1) + "\t" + cellNr + "\t" + round(keepX[k]) + "\t" + round(keepY[k])
                         + "\t" + exclText + "\t" + edgeText + "\t" + necText + "\t" + nA + "\t" + classNames[iA];
                if (hasB) cellLine = cellLine + "\t" + nB + "\t" + classNames[iB];
                chunk = chunk + cellLine + "\n";
                chunkN++;
                if (chunkN >= 400) {
                    File.append(substring(chunk, 0, lengthOf(chunk) - 1), cellPath);
                    chunk = "";
                    chunkN = 0;
                }

                if (isExcl) {
                    nExcl++;
                } else {
                    nNuc++;
                    sumA = sumA + nA;
                    clsA[iA] = clsA[iA] + 1;
                    isDPcell = false;
                    if (hasB) {
                        sumB = sumB + nB;
                        clsB[iB] = clsB[iB] + 1;
                        if (posA && posB) {
                            nDP++;
                            isDPcell = true;
                        }
                        if (posA && !posB) onlyA++;
                        if (!posA && posB) onlyB++;
                        if (!posA && !posB) negBoth++;
                    }

                    if (doEdge) {
                        for (b = 0; b < nEdge; b++) {
                            inBin = (dEdge >= edgeLow[b]);
                            if (edgeHigh[b] >= 0) inBin = inBin && (dEdge < edgeHigh[b]);
                            if (inBin) {
                                edgeTot[b] = edgeTot[b] + 1;
                                edgeClsA[b * 4 + iA] = edgeClsA[b * 4 + iA] + 1;
                                if (hasB) edgeClsB[b * 4 + iB] = edgeClsB[b * 4 + iB] + 1;
                                if (isDPcell) edgeDP[b] = edgeDP[b] + 1;
                            }
                        }
                    }
                    if (dNec >= 0) {
                        kS = floor(dNec / shellW);
                        if (kS > nShell) kS = nShell;
                        necTot[kS] = necTot[kS] + 1;
                        necClsA[kS * 4 + iA] = necClsA[kS * 4 + iA] + 1;
                        if (hasB) necClsB[kS * 4 + iB] = necClsB[kS * 4 + iB] + 1;
                        if (isDPcell) necDP[kS] = necDP[kS] + 1;
                    }
                }
            }
        }
        if (chunkN > 0) {
            File.append(substring(chunk, 0, lengthOf(chunk) - 1), cellPath);
            chunk = "";
            chunkN = 0;
        }

        // --- Punkte nach eigener Position: Auswertflaeche, Rand-Bins, Nekrose-Schalen ---
        punctaPass(spAX, spAY, labA, m + 1, exclS, edgeID, necDistID, fx, fy, dw, dh, pxD, edgeLow, edgeHigh, nEdge, shellW, nShell);
        ppTotA = ppTotal;
        ppEdgeA = Array.copy(ppEdge);
        ppNecA = Array.copy(ppNec);
        ppTotB = 0;
        ppEdgeB = newArray(nEdge);
        ppNecB = newArray(nShellBins);
        if (hasB) {
            punctaPass(spBX, spBY, labB, m + 1, exclS, edgeID, necDistID, fx, fy, dw, dh, pxD, edgeLow, edgeHigh, nEdge, shellW, nShell);
            ppTotB = ppTotal;
            ppEdgeB = Array.copy(ppEdge);
            ppNecB = Array.copy(ppNec);
        }

        if (edgeID != -1) closeID(edgeID);
        if (necDistID != -1) closeID(necDistID);
        closeID(exclS);

        // --- Zeile pro ROI ---
        density = 0;
        if (validArea > 0) density = nNuc / (validArea / 1000000);
        perA = 0;
        pPosA = 0;
        if (nNuc > 0) {
            perA = sumA / nNuc;
            pPosA = 100 * (nNuc - clsA[0]) / nNuc;
        }
        roiLine = name + "\t" + (m + 1) + "\t" + fmt(metaArea, 1) + "\t" + fmt(metaArea - validArea, 1) + "\t" + fmt(validArea, 1)
                + "\t" + nNuc + "\t" + nExcl + "\t" + fmt(density, 1)
                + "\t" + sumA + "\t" + fmt(perA, 4) + "\t" + clsA[0] + "\t" + clsA[1] + "\t" + clsA[2] + "\t" + clsA[3] + "\t" + fmt(pPosA, 3);
        if (hasB) {
            perB = 0;
            pPosB = 0;
            pDP = 0;
            if (nNuc > 0) {
                perB = sumB / nNuc;
                pPosB = 100 * (nNuc - clsB[0]) / nNuc;
                pDP = 100 * nDP / nNuc;
            }
            roiLine = roiLine + "\t" + sumB + "\t" + fmt(perB, 4) + "\t" + clsB[0] + "\t" + clsB[1] + "\t" + clsB[2] + "\t" + clsB[3] + "\t" + fmt(pPosB, 3)
                    + "\t" + nDP + "\t" + fmt(pDP, 3) + "\t" + onlyA + "\t" + onlyB + "\t" + negBoth;
        }
        perKA = 0;
        if (validArea > 0) perKA = ppTotA / (validArea / 1000);
        roiLine = roiLine + "\t" + ppTotA + "\t" + fmt(perKA, 4);
        if (hasB) {
            perKB = 0;
            if (validArea > 0) perKB = ppTotB / (validArea / 1000);
            roiLine = roiLine + "\t" + ppTotB + "\t" + fmt(perKB, 4);
        }
        outRoi = outRoi + roiLine + "\n";

        // --- Zeilen pro Bin: Metastasenrand ---
        if (doEdge) {
            for (b = 0; b < nEdge; b++) {
                hiText = "" + edgeHigh[b];
                if (edgeHigh[b] < 0) hiText = "unbegrenzt";
                outBin = outBin + classRow(name, m + 1, "Metastasenrand", edgeNames[b], edgeLow[b], hiText, nameA,
                         edgeClsA[b * 4], edgeClsA[b * 4 + 1], edgeClsA[b * 4 + 2], edgeClsA[b * 4 + 3], "-", edgeAreaArr[b], ppEdgeA[b]);
                if (hasB) {
                    outBin = outBin + classRow(name, m + 1, "Metastasenrand", edgeNames[b], edgeLow[b], hiText, nameB,
                             edgeClsB[b * 4], edgeClsB[b * 4 + 1], edgeClsB[b * 4 + 2], edgeClsB[b * 4 + 3], "-", edgeAreaArr[b], ppEdgeB[b]);
                    outBin = outBin + dpRow(name, m + 1, "Metastasenrand", edgeNames[b], edgeLow[b], hiText, edgeTot[b], edgeDP[b], "-", edgeAreaArr[b]);
                }
            }
        }

        // --- Zeilen pro Schale: Nekroserand ---
        if (doNec && necR >= 0) {
            for (b = 0; b < nShellBins; b++) {
                lo = b * shellW;
                binLabel = lo + "-" + (lo + shellW) + "um";
                hiText = "" + (lo + shellW);
                if (b == nShell) {
                    binLabel = ">" + lo + "um";
                    hiText = "unbegrenzt";
                }
                outBin = outBin + classRow(name, m + 1, "Nekroserand", binLabel, lo, hiText, nameA,
                         necClsA[b * 4], necClsA[b * 4 + 1], necClsA[b * 4 + 2], necClsA[b * 4 + 3], necTouches, necAreaArr[b], ppNecA[b]);
                if (hasB) {
                    outBin = outBin + classRow(name, m + 1, "Nekroserand", binLabel, lo, hiText, nameB,
                             necClsB[b * 4], necClsB[b * 4 + 1], necClsB[b * 4 + 2], necClsB[b * 4 + 3], necTouches, necAreaArr[b], ppNecB[b]);
                    outBin = outBin + dpRow(name, m + 1, "Nekroserand", binLabel, lo, hiText, necTot[b], necDP[b], necTouches, necAreaArr[b]);
                }
            }
        }
    }

    File.saveString(outRoi, outDir + "Ergebnisse_pro_ROI_" + label + ".txt");
    if (doEdge || doNec) File.saveString(outBin, outDir + "Ergebnisse_pro_Bin_" + label + ".txt");

    run("Clear Results");
    run("Close All");
    roiManager("reset");
}

print("Fertig. Ergebnisse in: " + outDir);
showMessage("Fertig", "FISH-Auswertung abgeschlossen.\n\nErgebnisse, ROIs und Zusatzbilder liegen in:\n" + outDir);
