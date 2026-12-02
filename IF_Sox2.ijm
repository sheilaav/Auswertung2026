// =====================================================================
// IF_Sox2_Neu.ijm   (Sox2 - doppelpositive Kerne, nur Signal INNERHALB der Kerne)
// Fiji / ImageJ 1.54t
//
// Prinzip (Pixelebene):
//   Kernmaske   = DAPI-Kerne (Threshold + Watershed), optional leicht geschrumpft
//   Sox2-Maske  = Sox2-Pixel ueber dem Schwellenwert (optional Groessenfilter)
//   Doppelpositive Flaeche = Kernmaske UND Sox2-Maske
// Nur diese Ueberlappung wird gewertet. Sox2-Signal AUSSERHALB der Kerne
// (Zytoplasma, Kernrand) wird nicht gezaehlt, aber im Kontrollbild sichtbar gemacht.
// Ein Kern gilt als doppelpositiv, wenn mindestens X % seiner (geschrumpften)
// Kernflaeche Sox2-Signal enthaelt (X im Dialog).
//
// Ausgabe: Gesamtkernzahl, doppelpositive Kerne, % doppelpositiv, doppelpositive Kerne
// pro 100 / 1000 / 10000 Kerne, sowie Flaechenwerte (Kernflaeche, Sox2-Flaeche in Kernen,
// nicht gewertetes Sox2-Signal). Optional: Abstand zum Metastasenrand (6 Bins).
//
// ROI-Workflow wie in den anderen IF_*-Makros (Metastase, Nekrose, Ausschluss;
// ROI-Dateien werden geteilt). Kerne, deren Mittelpunkt in Nekrose oder Ausschluss
// liegt, werden nicht mitgezaehlt.
//
// Kontrollbilder (Ordner Auswertung_IF_Neu):
//   <Bild>_Kerne_<Marker>.png : weiss = doppelpositiver Kern, mittelgrau = Kern ohne Sox2,
//        dunkelgrau (hell) = Sox2-Signal ausserhalb der Kerne (nicht gewertet),
//        sehr dunkel = ausgeschlossener Kern (Nekrose/Artefakt), schwarz = Hintergrund
//   <Bild>_Original_<Marker>.png, <Bild>_DAPI_<Marker>.png, <Bild>_ROI_Overlay.png
// =====================================================================

requires("1.54t");
setOption("BlackBackground", true);

var useComma = false;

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

function filterSmall(maskID, minPx) {
    selectImage(maskID);
    run("Select None");
    if (minPx <= 1) {
        run("Duplicate...", "title=filt");
        return getImageID();
    }
    run("Analyze Particles...", "size=" + minPx + "-Infinity pixel show=[Count Masks]");
    setThreshold(1, 1e9);
    run("Convert to Mask");
    return getImageID();
}

function buildDistanceMap(roiIdx, w, h, padPx) {

    newImage("maskTmp", "8-bit black", w, h, 1);
    roiManager("select", roiIdx);
    setColor(255);
    fill();
    run("Select None");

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

// ---------- Einstellungen ----------
inDir  = getDirectory("Ordner mit den .nd2-Dateien waehlen");
outDir = inDir + "Auswertung_IF_Neu" + File.separator;
File.makeDirectory(outDir);

thrModes = newArray("Fester Wert", "Otsu", "Triangle", "Li", "MaxEntropy", "Yen", "Moments", "Huang", "RenyiEntropy", "IsoData", "Mean", "Default");
nucModes = newArray("Otsu", "Triangle", "Li", "Huang", "MaxEntropy", "RenyiEntropy", "Yen", "Moments", "IsoData", "Mean", "Default", "Fester Wert");

Dialog.create("Sox2 - doppelpositive Kerne (nur Signal in den Kernen)");
Dialog.addString("Marker (fuer Dateinamen):", "Sox2");
Dialog.addNumber("Kanal Sox2:", 2);
Dialog.addMessage("--- DAPI-Kernsegmentierung (C1) ---");
Dialog.addChoice("Schwellenwert-Methode fuer Kerne:", nucModes, "Otsu");
Dialog.addNumber("Minimale Kerngroesse (um2):", 15);
Dialog.addNumber("Maximale Kerngroesse (um2):", 300);
Dialog.addNumber("Minimale Rundheit (0-1):", 0.30);
Dialog.addNumber("Fester DAPI-Schwellenwert (nur wenn Methode = Fester Wert, Rohwerte):", 500);
Dialog.addNumber("DAPI-Gauss-Weichzeichnung vor dem Threshold (sigma in Pixel, 0 = aus):", 0);
Dialog.addMessage("--- Sox2-Signalmaske (PIXEL-Schwellenwert, z.B. mit IF_Schwellenwert_Hilfe bestimmen) ---");
Dialog.addChoice("Modus:", thrModes, "Fester Wert");
Dialog.addNumber("Fester Schwellenwert (Rohwerte):", 1500);
Dialog.addCheckbox("16-bit-Histogramm fuer automatische Methoden nutzen (bei Fehlermeldung abwaehlen)", true);
Dialog.addNumber("Mindestgroesse Sox2-Signalobjekte (um2, 0 = aus):", 0);
Dialog.addNumber("Gauss-Weichzeichnung nur fuer Maske (sigma in Pixel, 0 = aus):", 0);
Dialog.addMessage("--- Doppelpositiv-Kriterium ---");
Dialog.addNumber("Kernmaske schrumpfen um (um; schliesst Kernrand/Zytoplasma-Ueberlappung aus, 0 = aus):", 0.5);
Dialog.addNumber("Mindestanteil der Kernflaeche mit Sox2-Signal (%):", 30);
Dialog.addMessage("--- Abstandsanalyse ---");
Dialog.addCheckbox("Abstand zum Metastasenrand (0-50/50-100/100-150/>150 sowie 0-100/0-150 um)", true);
Dialog.addMessage("--- Ausgabe ---");
Dialog.addCheckbox("Dezimaltrennzeichen Komma statt Punkt (fuer direkten Excel-Import)", false);
Dialog.addCheckbox("Gespeicherte ROIs wiederverwenden (falls vorhanden)", true);
Dialog.show();

marker    = Dialog.getString();
pocCh     = Dialog.getNumber();
minNuc    = Dialog.getNumber();
maxNuc    = Dialog.getNumber();
minCirc   = Dialog.getNumber();
fixedDapi = Dialog.getNumber();
dapiSigma = Dialog.getNumber();
fixedThr  = Dialog.getNumber();
minUm2    = Dialog.getNumber();
sigma     = Dialog.getNumber();
erodeUm   = Dialog.getNumber();
minFrac   = Dialog.getNumber();
nucMethod = Dialog.getChoice();
thrMode   = Dialog.getChoice();
use16     = Dialog.getCheckbox();
doEdge    = Dialog.getCheckbox();
useComma  = Dialog.getCheckbox();
reuseROIs = Dialog.getCheckbox();

autoOpt = " dark";
if (use16) autoOpt = " dark 16-bit";

getDateAndTime(yr, mo, dow, dom, hr, mi, sc, ms);
paramText = "Auswertung: " + marker + "\n"
          + "Datum: " + dom + "." + (mo + 1) + "." + yr + " " + hr + ":" + mi + "\n"
          + "Makro: IF_Sox2_Neu.ijm (Pixelebene: Kernmaske UND Sox2-Maske)\n"
          + "Ordner: " + inDir + "\n"
          + "Kanal Sox2: " + pocCh + "\n"
          + "Kern-Segmentierung: " + nucMethod + " (fester DAPI-Wert " + fixedDapi + ", Gauss sigma " + dapiSigma + "), Groesse " + minNuc + "-" + maxNuc + " um2, Rundheit >= " + minCirc + "\n"
          + "Sox2-Schwellenwert: " + thrMode + ", fester Wert " + fixedThr + " (Pixel)\n"
          + "Mindestgroesse Sox2-Objekte (um2): " + minUm2 + "; Gauss sigma (Pixel): " + sigma + "\n"
          + "Kernmaske geschrumpft um (um): " + erodeUm + "\n"
          + "Doppelpositiv ab Kernflaechenanteil mit Sox2 (%): " + minFrac + "\n"
          + "Abstand zum Metastasenrand: " + doEdge + "\n";
File.saveString(paramText, outDir + "Parameter_" + marker + ".txt");

allFiles = getFileList(inDir);
files = newArray(0);
for (i = 0; i < allFiles.length; i++) {
    if (endsWith(toLowerCase(allFiles[i]), ".nd2"))
        files = Array.concat(files, allFiles[i]);
}
if (files.length == 0) exit("Keine .nd2-Dateien im gewaehlten Ordner gefunden.");

hdrCell = "Bild\tROI_Nr\tZell_Nr\tKern_Flaeche_um2\tAnteil_Kernflaeche_mit_Sox2_Prozent\tAusgeschlossen\tDoppelpositiv\tDistanz_Rand_um\n";
hdrRoi  = "Bild\tROI_Nr\tSchwellenwert\tGesamtkernzahl\tDoppelpositive_Kerne\tNegative_Kerne\tAusgeschlossene_Kerne"
        + "\tProzent_Doppelpositiv\tDP_pro_100_Kerne\tDP_pro_1000_Kerne\tDP_pro_10000_Kerne"
        + "\tKernflaeche_ausgewertet_um2\tSox2_in_Kernen_um2\tDP_Flaeche_um2\tProzent_Kernflaeche_mit_Sox2\tSox2_nicht_gewertet_um2\n";
hdrImg  = "Bild\tAnzahl_ROIs\tGesamtkernzahl\tDoppelpositive_Kerne\tNegative_Kerne\tAusgeschlossene_Kerne"
        + "\tProzent_Doppelpositiv\tDP_pro_100_Kerne\tDP_pro_1000_Kerne\tDP_pro_10000_Kerne\n";
hdrBin  = "Bild\tROI_Nr\tReferenz\tBin\tVon_um\tBis_um\tGesamtkernzahl\tDoppelpositive_Kerne\tNegative_Kerne\tProzent_Doppelpositiv\tDP_pro_1000_Kerne\n";
outCell = hdrCell;
outRoi  = hdrRoi;
outImg  = hdrImg;
outBin  = hdrBin;

edgeNames = newArray("0-50um", "50-100um", "100-150um", ">150um", "0-100um", "0-150um");
edgeLow   = newArray(0, 50, 100, 150, 0, 0);
edgeHigh  = newArray(50, 100, 150, -1, 100, 150);

run("Close All");
roiManager("reset");
run("ROI Manager...");

for (f = 0; f < files.length; f++) {
    name = files[f];
    baseName = substring(name, 0, lastIndexOf(name, "."));
    print("(" + (f + 1) + "/" + files.length + ") " + name);

    run("Bio-Formats Importer", "open=[" + inDir + name + "] color_mode=Composite view=Hyperstack stack_order=XYCZT");
    origID = getImageID();
    getDimensions(w, h, nC, nZ, nT);
    getPixelSize(pxUnit, pixelW, pixelH, pixelD);

    if (nC < pocCh) {
        print("   -> uebersprungen: Bild hat nur " + nC + " Kanaele.");
        run("Close All");
        continue;
    }
    if (nZ > 1) {
        run("Z Project...", "projection=[Max Intensity]");
        zID = getImageID();
        selectImage(origID);
        close();
        origID = zID;
        print("   -> Z-Stack erkannt, Max-Projektion erstellt.");
    }
    if (nC > 1) Stack.setDisplayMode("composite");
    print("   -> Pixelgroesse: " + pixelW + " " + pxUnit);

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

    selectImage(origID);
    run("Select None");
    run("Duplicate...", "title=C1_DAPI duplicate channels=1");
    dapiID = getImageID();
    selectImage(origID);
    run("Select None");
    run("Duplicate...", "title=POI duplicate channels=" + pocCh);
    chID = getImageID();

    newImage("ctrl", "8-bit black", w, h, 1);
    ctrlID = getImageID();
    padPx = round(150 / pixelW) + 10;
    minPx = round(minUm2 / (pixelW * pixelH));
    erodePx = round(erodeUm / pixelW);

    sumNuc = 0; sumDP = 0; sumNeg = 0; sumExcl = 0;

    for (m = 0; m < nRois; m++) {
        r = metaIdx[m];
        necR = necIdx[m];
        suffix = metaSuf[m];

        // --- Masken: Metastase, Ausgeschlossenes, Auswertflaeche ---
        metaMaskID = makeRoiMask(r, w, h);
        exclID = blankMask(w, h);
        if (necR >= 0) {
            nm = makeRoiMask(necR, w, h);
            exclID = orMask(exclID, nm);
        }
        for (j = 0; j < nTotal; j++) {
            selectImage(chID);
            roiManager("select", j);
            if (startsWith(Roi.getName(), "Ausschluss_" + suffix + "_")) {
                em = makeRoiMask(j, w, h);
                exclID = orMask(exclID, em);
            }
        }
        selectImage(chID);
        run("Select None");
        validID = subMask(metaMaskID, exclID);

        // --- Sox2-Schwellenwert (Pixel) ---
        if (thrMode == "Fester Wert") {
            thrVal = fixedThr;
        } else {
            selectImage(validID);
            run("Create Selection");
            selectImage(chID);
            run("Restore Selection");
            setAutoThreshold(thrMode + autoOpt);
            getThreshold(thrVal, dummyUpper);
            resetThreshold();
            run("Select None");
        }

        // --- Sox2-Signalmaske (nur Auswertflaeche, ggf. Groessenfilter) ---
        selectImage(chID);
        run("Select None");
        run("Duplicate...", "title=src");
        if (sigma > 0) run("Gaussian Blur...", "sigma=" + sigma);
        setThreshold(thrVal, 1e9);
        run("Convert to Mask");
        sigRawID = getImageID();
        sigValidID = andMask(sigRawID, validID);
        closeID(sigRawID);
        sID = filterSmall(sigValidID, minPx);
        closeID(sigValidID);

        // --- Kerne in der Metastasen-ROI segmentieren (Liste + binaere Kernmaske) ---
        selectImage(dapiID);
        run("Select None");
        run("Duplicate...", "title=DAPI_dup");
        dupID = getImageID();
        if (dapiSigma > 0) run("Gaussian Blur...", "sigma=" + dapiSigma);
        if (nucMethod == "Fester Wert") {
            setThreshold(fixedDapi, 1e9);
        } else {
            roiManager("select", r);
            setAutoThreshold(nucMethod + " dark");
            run("Select None");
        }
        run("Convert to Mask");
        run("Watershed");
        roiManager("select", r);
        countBefore = roiManager("count");
        run("Analyze Particles...", "size=" + minNuc + "-" + maxNuc + " circularity=" + minCirc + "-1.00 show=[Count Masks] add");
        countAfter = roiManager("count");
        nSeg = countAfter - countBefore;
        nmID = getImageID();
        setThreshold(1, 1e9);
        run("Convert to Mask");
        selectImage(dupID);
        close();

        // --- Kernmaske (ggf. geschrumpft), doppelpositive Flaeche, nicht gewertetes Signal ---
        selectImage(nmID);
        run("Select None");
        run("Duplicate...", "title=nmE");
        nmEID = getImageID();
        if (erodePx >= 1) run("Minimum...", "radius=" + erodePx);
        dpID = andMask(sID, nmEID);
        ignoredID = subMask(sID, nmEID);
        ignoredArea = countWhite(ignoredID) * pixelW * pixelH;

        // Kontrollbild: nicht gewertetes Sox2-Signal (ausserhalb der Kerne)
        selectImage(ignoredID);
        run("Duplicate...", "title=ign70");
        ign70ID = getImageID();
        run("Multiply...", "value=0.275");
        imageCalculator("Max", ctrlID, ign70ID);
        closeID(ign70ID);

        // --- Abstand zum Metastasenrand (randkorrigiert) ---
        distID = -1;
        if (doEdge) distID = buildDistanceMap(r, w, h, padPx);
        binTot = newArray(edgeNames.length);
        binDP = newArray(edgeNames.length);

        // --- Pro Kern messen und klassifizieren ---
        nNuc = 0; nDP = 0; nNeg = 0; nExcl = 0;
        sumEro = 0; sumOv = 0; sumDPArea = 0;
        for (k = 0; k < nSeg; k++) {
            idx = countBefore + k;
            selectImage(chID);
            roiManager("select", idx);
            getSelectionBounds(bx, by, bw, bh);
            cx = round(bx + bw / 2);
            cy = round(by + bh / 2);
            nucArea = getValue("Area");

            selectImage(dpID);
            roiManager("select", idx);
            mDP = getValue("Mean");
            selectImage(nmEID);
            roiManager("select", idx);
            mNe = getValue("Mean");

            frac = 0;
            if (mNe > 0) frac = mDP / mNe;
            eroArea = nucArea * mNe / 255;
            ovArea = nucArea * mDP / 255;
            isDP = ((100 * frac >= minFrac) && (mNe > 0));

            selectImage(exclID);
            isExcl = getPixel(cx, cy) > 0;

            distUm = -1;
            distText = "-";
            if (doEdge) {
                selectImage(distID);
                distUm = getPixel(cx, cy) * pixelW;
                distText = fmt(distUm, 3);
            }

            grey = 130;
            exclText = "nein";
            dpText = "nein";
            if (isDP) {
                grey = 255;
                dpText = "ja";
            }
            if (isExcl) {
                grey = 25;
                exclText = "ja";
                dpText = "-";
                nExcl++;
            } else {
                nNuc++;
                sumEro = sumEro + eroArea;
                sumOv = sumOv + ovArea;
                if (isDP) {
                    nDP++;
                    sumDPArea = sumDPArea + ovArea;
                } else {
                    nNeg++;
                }
                if (doEdge) {
                    for (b = 0; b < edgeNames.length; b++) {
                        inBin = (distUm >= edgeLow[b]);
                        if (edgeHigh[b] >= 0) inBin = inBin && (distUm < edgeHigh[b]);
                        if (inBin) {
                            binTot[b] = binTot[b] + 1;
                            if (isDP) binDP[b] = binDP[b] + 1;
                        }
                    }
                }
            }

            selectImage(ctrlID);
            roiManager("select", idx);
            setColor(grey);
            fill();
            run("Select None");

            outCell = outCell + name + "\t" + (m + 1) + "\t" + (k + 1) + "\t" + fmt(nucArea, 3)
                    + "\t" + fmt(100 * frac, 2) + "\t" + exclText + "\t" + dpText + "\t" + distText + "\n";
        }

        // --- Kern-ROIs wieder entfernen (Metastasen-Indizes bleiben stabil) ---
        if (nSeg > 0) {
            delIdx = newArray(nSeg);
            for (k = 0; k < nSeg; k++) delIdx[k] = countBefore + k;
            selectImage(chID);
            roiManager("select", delIdx);
            roiManager("delete");
            run("Select None");
        }

        closeID(sID);
        closeID(nmID);
        closeID(nmEID);
        closeID(dpID);
        closeID(ignoredID);
        closeID(validID);
        closeID(metaMaskID);
        closeID(exclID);

        if (doEdge) {
            closeID(distID);
            for (b = 0; b < edgeNames.length; b++) {
                bNeg = binTot[b] - binDP[b];
                bPct = 0;
                bP1000 = 0;
                if (binTot[b] > 0) {
                    bPct = 100 * binDP[b] / binTot[b];
                    bP1000 = 1000 * binDP[b] / binTot[b];
                }
                hiText = "" + edgeHigh[b];
                if (edgeHigh[b] < 0) hiText = "unbegrenzt";
                outBin = outBin + name + "\t" + (m + 1) + "\tMetastasenrand\t" + edgeNames[b] + "\t" + edgeLow[b] + "\t" + hiText
                       + "\t" + binTot[b] + "\t" + binDP[b] + "\t" + bNeg + "\t" + fmt(bPct, 4) + "\t" + fmt(bP1000, 4) + "\n";
            }
        }

        pct = 0; p100 = 0; p1000 = 0; p10000 = 0; pArea = 0;
        if (nNuc > 0) {
            pct = 100 * nDP / nNuc;
            p100 = 100 * nDP / nNuc;
            p1000 = 1000 * nDP / nNuc;
            p10000 = 10000 * nDP / nNuc;
        }
        if (sumEro > 0) pArea = 100 * sumOv / sumEro;
        outRoi = outRoi + name + "\t" + (m + 1) + "\t" + fmt(thrVal, 2) + "\t" + nNuc + "\t" + nDP + "\t" + nNeg + "\t" + nExcl
               + "\t" + fmt(pct, 4) + "\t" + fmt(p100, 4) + "\t" + fmt(p1000, 4) + "\t" + fmt(p10000, 4)
               + "\t" + fmt(sumEro, 3) + "\t" + fmt(sumOv, 3) + "\t" + fmt(sumDPArea, 3) + "\t" + fmt(pArea, 3)
               + "\t" + fmt(ignoredArea, 3) + "\n";

        sumNuc += nNuc; sumDP += nDP; sumNeg += nNeg; sumExcl += nExcl;
    }

    imgPct = 0; img100 = 0; img1000 = 0; img10000 = 0;
    if (sumNuc > 0) {
        imgPct = 100 * sumDP / sumNuc;
        img100 = 100 * sumDP / sumNuc;
        img1000 = 1000 * sumDP / sumNuc;
        img10000 = 10000 * sumDP / sumNuc;
    }
    outImg = outImg + name + "\t" + nRois + "\t" + sumNuc + "\t" + sumDP + "\t" + sumNeg + "\t" + sumExcl
           + "\t" + fmt(imgPct, 4) + "\t" + fmt(img100, 4) + "\t" + fmt(img1000, 4) + "\t" + fmt(img10000, 4) + "\n";

    // ---------- Kontrollbilder ----------
    selectImage(ctrlID);
    saveAs("PNG", outDir + baseName + "_Kerne_" + marker + ".png");

    selectImage(chID);
    run("Select None");
    run("Duplicate...", "title=viewPOI");
    run("Enhance Contrast", "saturated=0.35");
    run("8-bit");
    saveAs("PNG", outDir + baseName + "_Original_" + marker + ".png");

    selectImage(dapiID);
    run("Select None");
    run("Duplicate...", "title=viewDAPI");
    run("Enhance Contrast", "saturated=0.35");
    run("8-bit");
    saveAs("PNG", outDir + baseName + "_DAPI_" + marker + ".png");

    File.saveString(outCell, outDir + "Ergebnisse_pro_Zelle_" + marker + ".txt");
    File.saveString(outRoi, outDir + "Ergebnisse_pro_ROI_" + marker + ".txt");
    File.saveString(outImg, outDir + "Ergebnisse_pro_Bild_" + marker + ".txt");
    if (doEdge) File.saveString(outBin, outDir + "Ergebnisse_pro_Bin_" + marker + ".txt");

    run("Clear Results");
    run("Close All");
    roiManager("reset");
}

print("Fertig. Ergebnisse in: " + outDir);
showMessage("Fertig", "Sox2-Auswertung abgeschlossen.\n\nErgebnisse, ROIs und Kontrollbilder liegen in:\n" + outDir);
