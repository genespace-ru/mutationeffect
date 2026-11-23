package ru.biosoft.mutationeffect.calculators;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.CrypticSpliceSiteCalc.CrypticSpliceSite;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc.DisruptedSpliceSite;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.Fasta;
import ru.biosoft.mutationeffect.data.Genome;
import ru.biosoft.mutationeffect.data.Interval;

public class SpliceVariantLeadsToNMDCalc extends VariantAttributeCalculator {

	public static final String ATTR_NAME = "SpliceVariantLeadsToNMD";
	Genome genome;
	
	@Override
	public void init(AppContext context) throws Exception {
		require(SpliceVariantPreservesReadingFrameCalc.ATTR_NAME);
		require(ExonSkippingCalc.ATTR_NAME);
		require(CrypticSpliceSiteCalc.ATTR_NAME);
		require(DisruptedSpliceSiteCalc.ATTR_NAME);
		genome = Data.getData(Genome.class, context);
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		List<DisruptedSpliceSite> spliceSites = r.getAll(DisruptedSpliceSiteCalc.ATTR_NAME, DisruptedSpliceSite.class);
		for(DisruptedSpliceSite dss : spliceSites )
		{
			boolean nmdOccurs = isUndergoNMD(dss);
			dss.nmdOccurs = nmdOccurs;
			r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, nmdOccurs));
		}
	}
	
	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}
	

	public boolean isUndergoNMD(DisruptedSpliceSite dss) {
		//should we check first that dss.isDisrupted?
		//generally yes, but PVS1Calc have separate branch for dss.preservesReadingFrame that doesn't use result from this calcuilator 
		
		if (dss.preservesReadingFrame)
			return false;//in the case of cryptic splice site leading to coding part extension we should check stop codon in this part ???
		if (dss.crypticSpliceSite.exists)
			return getTransSeqInfo(dss).isNMDTarget;
		else if (dss.exonSkipping.occurs && dss.exonSkipping.skippedExonId >= dss.transcript.exonStarts.length - 1)// last 2 exons
			return false;//we should check new stop codon position here ???
		else
			return true;
	}
	
	static class TransSeqInfo {
		byte[] transSeq;
		int stopCodon;
		boolean isNMDTarget;
	}

	private TransSeqInfo getTransSeqInfo(DisruptedSpliceSite dss) {
		TransSeqInfo res = new TransSeqInfo();
		
		byte[] chrSeq = genome.chromosomes.get(dss.transcript.chrom);

		List<Integer> cdsSizes = new ArrayList<>();
		ByteArrayOutputStream buffer = new ByteArrayOutputStream();
		for (Interval exon : getCrypticCodingExons(dss)) {
			if (exon == null) {
				// non-coding exon
				cdsSizes.add(0);
			} else {
				cdsSizes.add(exon.end - exon.start);
				byte[] exonSeq = Arrays.copyOfRange(chrSeq, exon.start, exon.end);
				if (!dss.transcript.forwardStrand)
					exonSeq = Fasta.rc(exonSeq);
				try {
					buffer.write(exonSeq);
				} catch (IOException e) {
					throw new AssertionError();
				}
			}
		}

		res.transSeq = buffer.toByteArray();
		res.stopCodon = -1; 
		for (int x = 0; x + 2 < res.transSeq.length; x += 3) {
			String codon = new String(res.transSeq, x, 3).toUpperCase();
			if(codon.equals("TAA") || codon.equals("TAG") || codon.equals("TGA")) {
				res.stopCodon = x;
				break;
			}
		}
		
		if(res.stopCodon == -1)
		{
			res.isNMDTarget = true;// Actually non-stop decay (NSD) occurs.
			return res;
		}

		if (cdsSizes.size() == 1)
			res.isNMDTarget = false;
		else {
			int nmdCutoff = 0;
			for (int i = 0; i < cdsSizes.size() - 1; i++)// except last exon
				nmdCutoff += cdsSizes.get(i);
			// subtract 50bp of penultimate exon (or the whole exon if shorter then 50bp)
			nmdCutoff -= Math.min(cdsSizes.get(cdsSizes.size() - 2), 50);

			res.isNMDTarget = res.stopCodon <= nmdCutoff;
		}
		return res;
	}

	public List<Interval> getCrypticCodingExons(DisruptedSpliceSite dss) {
		List<Interval> codingExons = dss.transcript.getCodingExons();
		
		//why we talk about exonSkipping when evaluating cryptic splice site???
		int exonId = dss.exonSkipping.skippedExonId;// Skipped and changed exon are the same???
		exonId--;// make it zero based
		CrypticSpliceSite crSpliceSite = dss.crypticSpliceSite;// what if !crSpliceSite.exists ???
		if (codingExons.get(exonId) == null)// skipped exon is non-coding
			return codingExons;
		
		if ((dss.transcript.forwardStrand && dss.type.equals("donor"))
				|| (!dss.transcript.forwardStrand && dss.type.equals("acceptor")))
			codingExons.get(exonId).end = crSpliceSite.pos + 3;
		else if (dss.type.equals("acceptor"))
			codingExons.get(exonId).start = crSpliceSite.pos + 20;
		else
			codingExons.get(exonId).start = crSpliceSite.pos + 6;
		return codingExons;
	}
}
