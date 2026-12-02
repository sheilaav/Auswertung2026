// =====================================================================
// IF_Flaeche_Neu.ijm   (Car9 / Nxf3 / Dcc / Ndrg1 - Signal pro Flaeche)
// Fiji / ImageJ 1.54t
//
// Pro Metastase (ROI) wird die Flaeche bestimmt, in der der Marker-Kanal
// ueber dem Schwellenwert liegt. Ausgabe: absolute Flaechen UND Anteile,
// sodass du Signal pro Flaeche pro ROI auch selbst berechnen kannst.
//
// ROI-Workflow pro Bild (alles per Dialog, NICHT mit T bestaetigen):
//   Metastase einzeichnen  ->  optional Nekrose-Kern einzeichnen
//   ->  optional Artefakt-Ausschlussbereiche einzeichnen (z.B. einzelne
//   stark gefaerbte Zellen bei Car9)  ->  weitere Metastase?
//   ROIs werden als <Bildname>_ROIs.zip gespeichert (Namen: Meta_1,
//   Nekrose_1, Ausschluss_1_1 ...) und von allen IF_*_Neu-Makros geteilt.
//
// Auswertflaeche = Metastase minus Nekrose minus Ausschlussbereiche.
//
// Artefaktfilter (Dialog): Mindestgroesse der Signalobjekte (verwirft
// punktfoermige Artefakte) und optionale Gauss-Weichzeichnung, die NUR
// fuer die Maskenerzeugung genutzt wird (Intensitaeten werden immer am
// unveraenderten Bild gemessen).
//
// Kontrollbilder pro Bild (Ordner Auswertung_IF_Neu):
//   <Bild>_Signalmaske_<Marker>.png : weiss = Signal (ueber Schwellenwert),
//        schwarz = kein Signal (in der Auswertflaeche),
//        hellgrau = ausserhalb der Metastase, dunkelgrau = ausgeschlossen
//        (Nekrose / Artefakt-Ausschluss)
//   <Bild>_Original_<Marker>.png    : Marker-Kanal, Kontrast gestreckt
//   <Bild>_ROI_Overlay.png          : Merged-Kanal mit leicht markierten ROIs
//        (gelb = Metastase, rot = Nekrose, tuerkis = Ausschluss)
//
// Optional (v.a. Ndrg1): Auswertung nach Abstand
//   - zum Metastasenrand: 0-50 / 50-100 / 100-150 / >150 um, kumulativ 0-100 / 0-150 um
//   - zum Rand des Nekrose-Kerns: Schalen fester Breite (Profil, z.B. fuer
//     ringfoermige Anordnungen um die Nekrose)
// =====================================================================

requires("1.54t");
setOption("BlackBackground", true);

// ---------- globale Variablen (muessen mit var deklariert sein) ----------
var useComma = false;
var rgArea = 0;
var rgPosArea = 0;
var rgPct = 0;
var rgRaw = 0;
var rgIntDen = 0;
var rgMeanPos = 0;
var rgMeanAll = 0;
var rgIntDenPerArea = 0;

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

// 8-bit-Maske (255 = innerhalb der ROI) fuer ROI mit Index roiIdx
function makeRoiMask(roiIdx, w, h) {
    newImage("roiMask", "8-bit black", w, h, 1);
    id = getImageID();
    roiManager("select", roiIdx);
    setColor(255);
    fill();
    run("Select None");
    return id;
}

// a OR b (neues Bild); a und b werden geschlossen
function orMask(aID, bID) {
    imageCalculator("Max create", aID, bID);
    newID = getImageID();
    closeID(aID);
    closeID(bID);
    return newID;
}

// a AND b (neues Bild), a und b bleiben offen
function andMask(aID, bID) {
    imageCalculator("AND create", aID, bID);
    return getImageID();
}

// a minus b (neues Bild), a und b bleiben offen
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

// Summe der Intensitaeten (32-bit-Kanal chFID) ueber alle weissen Pixel der Maske
function sumMasked(chFID, maskID) {
    selectImage(maskID);
    run("Select None");
    run("Duplicate...", "title=m01");
    m01 = getImageID();
    run("Divide...", "value=255");
    imageCalculator("Multiply create 32-bit", chFID, m01);
    prodID = getImageID();
    getRawStatistics(nPix, meanVal);
    total = meanVal * nPix;
    closeID(prodID);
    closeID(m01);
    return total;
}

// Entfernt Objekte < minPx Pixel aus einer Maske; gibt IMMER ein neues Bild zurueck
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

// Flaechen-/Intensitaetskennzahlen fuer eine Region; Ergebnisse in rg*-Variablen
function measureRegion(regionID, posID, chFID, pw, ph) {
    regPx = countWhite(regionID);
    rgArea = regPx * pw * ph;
    rgPosArea = 0;
    rgPct = 0;
    rgRaw = 0;
    rgIntDen = 0;
    rgMeanPos = 0;
    rgMeanAll = 0;
    rgIntDenPerArea = 0;
    if (regPx > 0) {
        rgMeanAll = sumMasked(chFID, regionID) / regPx;
        posInID = andMask(posID, regionID);
        posPx = countWhite(posInID);
        if (posPx > 0) {
            rgRaw = sumMasked(chFID, posInID);
            rgMeanPos = rgRaw / posPx;
        }
        closeID(posInID);
        rgPosArea = posPx * pw * ph;
        rgPct = 100 * posPx / regPx;
        rgIntDen = rgRaw * pw * ph;
        rgIntDenPerArea = rgIntDen / rgArea;
    }
}

// Randkorrigierte 32-bit-Distanzkarte (Pixel-Einheiten) zum Metastasenrand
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

// 32-bit-Distanzkarte (Pixel) jedes Pixels zum naechsten Pixel der Maske targetID (255 = Zielobjekt)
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

// Kontrollbild fuer eine Metastase in das Gesamt-Kontrollbild eintragen
function addToCtrl(ctrlID, metaID, exclID, posID) {
    selectImage(metaID);
    run("Select None");
    run("Duplicate...", "title=invMeta");
    invID = getImageID();
    run("Invert");
    imageCalculator("Min", ctrlID, invID);
    closeID(invID);

    exclInMeta = andMask(exclID, metaID);
    selectImage(exclInMeta);
    run("Multiply...", "value=0.2");
    imageCalculator("Max", ctrlID, exclInMeta);
    closeID(exclInMeta);

    imageCalculator("Max", ctrlID, posID);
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


// ROIs interaktiv einzeichnen (Metastase, Nekrose, Ausschluss)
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

Dialog.create("IF-Flaechenquantifizierung (Car9 / Nxf3 / Dcc / Ndrg1)");
Dialog.addString("Marker (fuer Dateinamen):", "Car9");
Dialog.addNumber("Kanal Protein of Interest:", 2);
Dialog.addMessage("--- Signal-Schwellenwert ---");
Dialog.addChoice("Modus:", thrModes, "Fester Wert");
Dialog.addNumber("Fester Schwellenwert (Rohwerte):", 200);
Dialog.addCheckbox("16-bit-Histogramm fuer automatische Methoden nutzen (bei Fehlermeldung abwaehlen)", true);
Dialog.addMessage("--- Artefaktfilter ---");
Dialog.addNumber("Mindestgroesse Signalobjekte (um2, 0 = aus):", 0);
Dialog.addNumber("Gauss-Weichzeichnung nur fuer Maske (sigma in Pixel, 0 = aus):", 0);
Dialog.addMessage("--- Abstandsanalyse (v.a. Ndrg1) ---");
Dialog.addCheckbox("Abstand zum Metastasenrand (0-50/50-100/100-150/>150 sowie 0-100/0-150 um)", true);
Dialog.addCheckbox("Abstand zum Nekrose-Rand (Schalenprofil, nur Metastasen mit Nekrose-ROI)", true);
Dialog.addNumber("Schalenbreite (um):", 25);
Dialog.addNumber("Maximaler Abstand des Schalenprofils (um):", 300);
Dialog.addMessage("--- Ausgabe ---");
Dialog.addCheckbox("Dezimaltrennzeichen Komma statt Punkt (fuer direkten Excel-Import)", false);
Dialog.addCheckbox("Gespeicherte ROIs wiederverwenden (falls vorhanden)", true);
Dialog.show();

marker    = Dialog.getString();
pocCh     = Dialog.getNumber();
fixedThr  = Dialog.getNumber();
minUm2    = Dialog.getNumber();
sigma     = Dialog.getNumber();
shellW    = Dialog.getNumber();
maxDist   = Dialog.getNumber();
thrMode   = Dialog.getChoice();
use16     = Dialog.getCheckbox();
doEdge    = Dialog.getCheckbox();
doNec     = Dialog.getCheckbox();
useComma  = Dialog.getCheckbox();
reuseROIs = Dialog.getCheckbox();

autoOpt = " dark";
if (use16) autoOpt = " dark 16-bit";

// ---------- Parameterprotokoll ----------
getDateAndTime(yr, mo, dow, dom, hr, mi, sc, ms);
paramText = "Auswertung: " + marker + "\n"
          + "Datum: " + dom + "." + (mo + 1) + "." + yr + " " + hr + ":" + mi + "\n"
          + "Makro: IF_Flaeche_Neu.ijm\n"
          + "Ordner: " + inDir + "\n"
          + "Kanal: " + pocCh + "\n"
          + "Schwellenwert-Modus: " + thrMode + "\n"
          + "Fester Schwellenwert: " + fixedThr + "\n"
          + "16-bit-Histogramm (auto): " + use16 + "\n"
          + "Mindestgroesse Signalobjekte (um2): " + minUm2 + "\n"
          + "Gauss sigma (Pixel): " + sigma + "\n"
          + "Abstand zum Metastasenrand: " + doEdge + "\n"
          + "Abstand zum Nekrose-Rand: " + doNec + " (Schalenbreite " + shellW + " um, max " + maxDist + " um)\n";
File.saveString(paramText, outDir + "Parameter_" + marker + ".txt");

// ---------- Dateiliste ----------
allFiles = getFileList(inDir);
files = newArray(0);
for (i = 0; i < allFiles.length; i++) {
    if (endsWith(toLowerCase(allFiles[i]), ".nd2"))
        files = Array.concat(files, allFiles[i]);
}
if (files.length == 0) exit("Keine .nd2-Dateien im gewaehlten Ordner gefunden.");

// ---------- Ergebnis-Header ----------
hdrRoi = "Bild\tROI_Nr\tSchwellenwert\tMindestgroesse_um2\tMetastase_Flaeche_um2\tAusgeschlossen_um2\tAuswertflaeche_um2"
       + "\tFlaeche_positiv_um2\tProzent_Flaeche_positiv\tIntDen_positiv\tRawIntDen_positiv"
       + "\tMittlere_Intensitaet_positiv\tMittlere_Intensitaet_Auswertflaeche\tIntDen_positiv_pro_Auswertflaeche_um2\n";
hdrBin = "Bild\tROI_Nr\tReferenz\tBin\tVon_um\tBis_um\tRegion_Flaeche_um2\tFlaeche_positiv_um2\tProzent_Flaeche_positiv"
       + "\tIntDen_positiv\tRawIntDen_positiv\tMittlere_Intensitaet_positiv\tIntDen_positiv_pro_Region_um2\tNekrose_beruehrt_Bildrand\n";
outRoi = hdrRoi;
outBin = hdrBin;

edgeNames = newArray("0-50um", "50-100um", "100-150um", ">150um", "0-100um", "0-150um");
edgeLow   = newArray(0, 50, 100, 150, 0, 0);
edgeHigh  = newArray(50, 100, 150, -1, 100, 150);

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

    // ---------- Kanal extrahieren (16-bit und 32-bit-Kopie) ----------
    selectImage(origID);
    run("Select None");
    run("Duplicate...", "title=POI duplicate channels=" + pocCh);
    chID = getImageID();
    run("Select None");
    run("Duplicate...", "title=POI32");
    run("32-bit");
    chFID = getImageID();

    // Kontrollbild-Grundlage (hellgrau = ausserhalb der Metastasen)
    newImage("ctrl", "8-bit black", w, h, 1);
    ctrlID = getImageID();
    run("Add...", "value=90");

    padPx = round(150 / pixelW) + 10;
    minPx = round(minUm2 / (pixelW * pixelH));

    for (m = 0; m < nRois; m++) {
        r = metaIdx[m];
        necR = necIdx[m];
        suffix = metaSuf[m];

        // --- Masken: Metastase, Ausgeschlossenes, Auswertflaeche ---
        metaMaskID = makeRoiMask(r, w, h);
        exclID = blankMask(w, h);
        necTouches = "nein";
        if (necR >= 0) {
            nm = makeRoiMask(necR, w, h);
            exclID = orMask(exclID, nm);
            selectImage(chID);
            roiManager("select", necR);
            getSelectionBounds(nbx, nby, nbw, nbh);
            run("Select None");
            if (nbx <= 0 || nby <= 0 || (nbx + nbw) >= w || (nby + nbh) >= h) necTouches = "ja";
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

        metaArea = countWhite(metaMaskID) * pixelW * pixelH;

        // --- Schwellenwert ---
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

        // --- Signalmaske ---
        selectImage(chID);
        run("Select None");
        run("Duplicate...", "title=src");
        srcID = getImageID();
        if (sigma > 0) run("Gaussian Blur...", "sigma=" + sigma);
        setThreshold(thrVal, 1e9);
        run("Convert to Mask");
        sigRawID = getImageID();
        sigValidID = andMask(sigRawID, validID);
        closeID(sigRawID);
        posID = filterSmall(sigValidID, minPx);
        closeID(sigValidID);

        // --- Kennzahlen pro Metastase ---
        measureRegion(validID, posID, chFID, pixelW, pixelH);
        excludedArea = metaArea - rgArea;
        outRoi = outRoi + name + "\t" + (m + 1) + "\t" + fmt(thrVal, 2) + "\t" + fmt(minUm2, 3)
               + "\t" + fmt(metaArea, 3) + "\t" + fmt(excludedArea, 3) + "\t" + fmt(rgArea, 3)
               + "\t" + fmt(rgPosArea, 3) + "\t" + fmt(rgPct, 4) + "\t" + fmt(rgIntDen, 3) + "\t" + fmt(rgRaw, 1)
               + "\t" + fmt(rgMeanPos, 3) + "\t" + fmt(rgMeanAll, 3) + "\t" + fmt(rgIntDenPerArea, 5) + "\n";

        // --- Abstand zum Metastasenrand ---
        if (doEdge) {
            distID = buildDistanceMap(r, w, h, padPx);
            for (b = 0; b < edgeNames.length; b++) {
                rngID = rangeMask(distID, edgeLow[b] / pixelW, edgeHigh[b] / pixelW);
                regionID = andMask(rngID, validID);
                closeID(rngID);
                measureRegion(regionID, posID, chFID, pixelW, pixelH);
                closeID(regionID);
                hiText = "" + edgeHigh[b];
                if (edgeHigh[b] < 0) hiText = "unbegrenzt";
                outBin = outBin + name + "\t" + (m + 1) + "\tMetastasenrand\t" + edgeNames[b]
                       + "\t" + edgeLow[b] + "\t" + hiText
                       + "\t" + fmt(rgArea, 3) + "\t" + fmt(rgPosArea, 3) + "\t" + fmt(rgPct, 4)
                       + "\t" + fmt(rgIntDen, 3) + "\t" + fmt(rgRaw, 1) + "\t" + fmt(rgMeanPos, 3)
                       + "\t" + fmt(rgIntDenPerArea, 5) + "\t-\n";
            }
            closeID(distID);
        }

        // --- Abstand zum Nekrose-Rand (Schalenprofil) ---
        if (doNec && necR >= 0) {
            necTargetID = makeRoiMask(necR, w, h);
            necDistID = distanceToObject(necTargetID, w, h);
            closeID(necTargetID);
            nShell = floor(maxDist / shellW);
            for (k = 0; k <= nShell; k++) {
                lo = k * shellW;
                hi = (k + 1) * shellW;
                label = lo + "-" + hi + "um";
                hiPx = hi / pixelW;
                hiText = "" + hi;
                if (k == nShell) {
                    hiPx = -1;
                    label = ">" + lo + "um";
                    hiText = "unbegrenzt";
                }
                rngID = rangeMask(necDistID, lo / pixelW, hiPx);
                regionID = andMask(rngID, validID);
                closeID(rngID);
                measureRegion(regionID, posID, chFID, pixelW, pixelH);
                closeID(regionID);
                outBin = outBin + name + "\t" + (m + 1) + "\tNekroserand\t" + label
                       + "\t" + lo + "\t" + hiText
                       + "\t" + fmt(rgArea, 3) + "\t" + fmt(rgPosArea, 3) + "\t" + fmt(rgPct, 4)
                       + "\t" + fmt(rgIntDen, 3) + "\t" + fmt(rgRaw, 1) + "\t" + fmt(rgMeanPos, 3)
                       + "\t" + fmt(rgIntDenPerArea, 5) + "\t" + necTouches + "\n";
            }
            closeID(necDistID);
        }

        // --- Kontrollbild ergaenzen ---
        addToCtrl(ctrlID, metaMaskID, exclID, posID);

        closeID(posID);
        closeID(validID);
        closeID(exclID);
        closeID(metaMaskID);
    }

    // ---------- Kontrollbilder speichern ----------
    selectImage(ctrlID);
    saveAs("PNG", outDir + baseName + "_Signalmaske_" + marker + ".png");

    selectImage(chID);
    run("Select None");
    run("Duplicate...", "title=origView");
    run("Enhance Contrast", "saturated=0.35");
    run("8-bit");
    saveAs("PNG", outDir + baseName + "_Original_" + marker + ".png");

    // ---------- Nach jedem Bild speichern ----------
    File.saveString(outRoi, outDir + "Ergebnisse_pro_ROI_" + marker + ".txt");
    if (doEdge || doNec) File.saveString(outBin, outDir + "Ergebnisse_pro_Bin_" + marker + ".txt");

    run("Clear Results");
    run("Close All");
    roiManager("reset");
}

print("Fertig. Ergebnisse in: " + outDir);
showMessage("Fertig", "IF-Flaechenquantifizierung abgeschlossen.\n\nErgebnisse, ROIs und Kontrollbilder liegen in:\n" + outDir);
