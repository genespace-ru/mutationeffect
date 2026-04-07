package ru.biosoft.mutationeffect.calculators;

import java.util.Arrays;
import java.util.List;

import javax.json.Json;
import javax.json.JsonObjectBuilder;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.CrypticSpliceSiteCalc.CrypticSpliceSite;
import ru.biosoft.mutationeffect.calculators.ExonSkippingCalc.ExonSkipping;
import ru.biosoft.mutationeffect.calculators.vep.VEPCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPResult;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.Fasta;
import ru.biosoft.mutationeffect.data.Genome;
import ru.biosoft.mutationeffect.data.Interval;
import ru.biosoft.mutationeffect.data.Maxent;
import ru.biosoft.mutationeffect.data.Transcript;

public class DisruptedSpliceSiteCalc extends VariantAttributeCalculator {

	public static final String ATTR_NAME = "DisruptedSpliceSite";// calculated only for splice site variant

	public static class DisruptedSpliceSite implements JSONSerializable {
		public boolean isDisrupted;
		public double maxentFoldChange = 1;
		public double maxentAltScore = -1;
		public double maxentRefScore = -1;
		
		public int refseq_start, refseq_end;// zero based, [start,end)
		public byte[] refseq;
		public byte[] altseq;
		
		public String type;
		public String index;
		
		//transient data
		public Transcript transcript;
		public CrypticSpliceSite crypticSpliceSite;
		public ExonSkipping exonSkipping;
		public boolean preservesReadingFrame;
		public boolean nmdOccurs;
		public double percentOfProteinRemoved;
		
		@Override
		public JsonValue toJSON() {
			JsonObjectBuilder builder = Json.createObjectBuilder()
				.add("isDistupted", isDisrupted)
				.add("maxentFoldChange", maxentFoldChange)
				.add("maxentRefScore", maxentRefScore)
				.add("maxentAltScore", maxentAltScore)
				.add("type", type)
				.add("index", index);
			if(refseq != null)
				builder.add("refseq", new String(refseq));
			if(altseq != null)
				builder.add("altseq", new String(altseq));
			return builder.build();
		}

	}
	
	Genome genome;
	Maxent maxent;

	@Override
	public void init(AppContext context) throws Exception {
		require(VEPCalculator.ATTR_NAME);
		genome = Data.getData(Genome.class, context);
		maxent = Data.getData(Maxent.class, context);
	}

	@Override
	public void calculate(Variant v, Result r) throws Exception {
		// "splice_donor", "splice_acceptor";
		for (VEPResult vep : r.getAll(VEPCalculator.ATTR_NAME, VEPResult.class)) {
			if (!vep.vepConsequence.equals("splice_donor") && !vep.vepConsequence.equals("splice_acceptor"))
				continue;
			DisruptedSpliceSite res = parse(vep);
			calcMaxEntScore(res);
			isSpliceSiteDisrupted(res);
			res.transcript = vep.transcript;

			r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, res));
		}
	}

	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] { ATTR_NAME };
	}

	private void isSpliceSiteDisrupted(DisruptedSpliceSite res) {
		res.isDisrupted = res.altseq == null || (res.maxentFoldChange < PERCENT_THRESHOLD && res.maxentAltScore < 3);
	}
	

	private void calcMaxEntScore(DisruptedSpliceSite spliceSite) {
		if (spliceSite.type.equals("donor")) {
			spliceSite.maxentRefScore = maxent.score5(spliceSite.refseq);
			if(spliceSite.altseq != null)
				spliceSite.maxentAltScore = maxent.score5(spliceSite.altseq);
		} else if (spliceSite.type.equals("acceptor")) {
			spliceSite.maxentRefScore = maxent.score3(spliceSite.refseq);
			if(spliceSite.altseq != null)
				spliceSite.maxentAltScore = maxent.score3(spliceSite.altseq);
		} else
			throw new IllegalArgumentException();
		if(spliceSite.altseq != null)
			spliceSite.maxentFoldChange = spliceSite.maxentAltScore / spliceSite.maxentRefScore;

		spliceSite.maxentRefScore = Math.round(spliceSite.maxentRefScore * 100) / 100d;
		spliceSite.maxentAltScore = Math.round(spliceSite.maxentAltScore * 100) / 100d;
		spliceSite.maxentFoldChange = Math.round(spliceSite.maxentFoldChange * 100) / 100d;
	}

	// DONOR - 5' site, ACCEPTOR - 3' site
	// Define splice site boundaries
	static final int DONOR_EXON = 3;
	static final int DONOR_INTRON = 6;
	static final int ACCEPTOR_EXON = 3;
	static final int ACCEPTOR_INTRON = 20;
	public static final double PERCENT_THRESHOLD = 0.7;
	public static final double DONOR_THRESHOLD = 3;
	static final double ACCEPTOR_THRESHOLD = 3;

	private DisruptedSpliceSite parse(VEPResult r) {
		// extract refseq and altseq of splice site
		
		DisruptedSpliceSite spliceSite = new DisruptedSpliceSite();
		byte[] chrSeq = genome.chromosomes.get(r.variant.chr);

		List<Interval> introns = r.transcript.getIntrons();
		for (int intronIdx = 0; intronIdx < introns.size(); intronIdx++) {
			Interval intron = introns.get(intronIdx);
			for (int pos = r.variant.pos+1; pos < r.variant.pos+1 + r.variant.ref.length(); pos++) {// in the case of
																								// insertion/deletion
																								// first pos actually
																								// not changed
																								// (according to VCF
																								// specification) ???
				// pos is one-based, intron is zero based [start,end)
				int distanceToIntronStart = (pos - 1) - intron.from;
				int distanceToIntronEnd = (pos - 1) - intron.to;
				if (r.transcript.forwardStrand) {
					// Why we search for overlap with a whole splicing site, when PVS1 should only
					// consider mutation of 2-base region of intron??? (But this filtering done by VEP)
					//TODO: error here??? maxent needs 3bases from exon and 6 bases from intron, but here we take 2 bases from intron and 7 bases from exon
					if (distanceToIntronStart > -DONOR_EXON && distanceToIntronStart <= DONOR_INTRON)// [-2,-1,0,1,2,3,4,5,6]
					{
						spliceSite.type = "donor";
						spliceSite.refseq_start = intron.from - DONOR_EXON;
						spliceSite.refseq_end = intron.from + DONOR_INTRON;
						spliceSite.refseq = Arrays.copyOfRange(chrSeq, spliceSite.refseq_start, spliceSite.refseq_end);

						if (r.variant.ref.length() > 1 || r.variant.alt.length() > 1)// ins or del overlap splice site
						{
							spliceSite.altseq = null;// assume that splice site is always disrupted in this case. We should search
											// for nearby cryptic splice site in alternative sequence later.
						} else {
							// single nucleotide variant
							spliceSite.altseq = Arrays.copyOfRange(chrSeq, spliceSite.refseq_start, spliceSite.refseq_end);
							spliceSite.altseq[r.variant.pos - spliceSite.refseq_start] = (byte) r.variant.alt.charAt(0);
						}

						if (distanceToIntronStart >= 0)
							spliceSite.index = "IVS" + (intronIdx + 1) + "+" + (distanceToIntronStart + 1);
						else
							spliceSite.index = "EX" + (intronIdx + 1) + "" + distanceToIntronStart;

					}
					if (-ACCEPTOR_INTRON < distanceToIntronEnd && distanceToIntronEnd <= ACCEPTOR_EXON) {
						spliceSite.type = "acceptor";
						spliceSite.refseq_start = intron.to+1 - ACCEPTOR_INTRON;
						spliceSite.refseq_end = intron.to+1 + ACCEPTOR_EXON;
						spliceSite.refseq = Arrays.copyOfRange(chrSeq, spliceSite.refseq_start, spliceSite.refseq_end);

						if (r.variant.ref.length() > 1 || r.variant.alt.length() > 1)// ins or del overlap splice site
						{
							spliceSite.altseq = null;// assume that splice site is always disrupted in this case. We should search
											// for nearby cryptic splice site in alternative sequence later.
						} else {
							// single nucleotide variant
							spliceSite.altseq = Arrays.copyOfRange(chrSeq, spliceSite.refseq_start, spliceSite.refseq_end);
							spliceSite.altseq[r.variant.pos - spliceSite.refseq_start] = (byte) r.variant.alt.charAt(0);
						}

						if (distanceToIntronEnd > 0)
							spliceSite.index = "EX" + (intronIdx + 2) + "+" + distanceToIntronEnd;
						else
							spliceSite.index = "IVS" + (intronIdx + 1) + "" + (distanceToIntronEnd - 1);

						// System.err.println(type + " " + pos + " " + new String(refseq) + " " + new
						// String(altseq));
					}

				} else// reverse strand, TODO: rewrite by using relative coordinates
				{
					if (-ACCEPTOR_EXON <= distanceToIntronStart && distanceToIntronStart < ACCEPTOR_INTRON) {
						spliceSite.type = "acceptor";
						spliceSite.refseq_start = intron.from - ACCEPTOR_EXON;
						spliceSite.refseq_end = intron.from + ACCEPTOR_INTRON;
						spliceSite.refseq = Fasta.rc(Arrays.copyOfRange(chrSeq, spliceSite.refseq_start, spliceSite.refseq_end));
						if (r.variant.ref.length() > 1 || r.variant.alt.length() > 1)// ins or del overlap splice site
						{
							spliceSite.altseq = null;// assume that splice site is always disrupted in this case. We should search
											// for nearby cryptic splice site in alternative sequence later.
						} else {
							// single nucleotide variant
							spliceSite.altseq = Arrays.copyOfRange(chrSeq, spliceSite.refseq_start, spliceSite.refseq_end);
							spliceSite.altseq[r.variant.pos - spliceSite.refseq_start] = (byte) r.variant.alt.charAt(0);
							spliceSite.altseq = Fasta.rc(spliceSite.altseq);
						}

						if (distanceToIntronStart >= 0)
							spliceSite.index = "IVS" + (introns.size() - intronIdx) + "-" + (distanceToIntronStart + 1);
						else
							spliceSite.index = "EX" + (introns.size() - intronIdx + 1) + "+" + (-distanceToIntronStart);

						// System.err.println(type + " " + pos + " " + new String(refseq) + " " + new
						// String(altseq));
					}
					if (-DONOR_INTRON < distanceToIntronEnd && distanceToIntronEnd <= DONOR_EXON) {
						spliceSite.type = "donor";
						spliceSite.refseq_start = intron.to+1 - DONOR_INTRON;
						spliceSite.refseq_end = intron.to+1 + DONOR_EXON;
						spliceSite.refseq = Arrays.copyOfRange(chrSeq, spliceSite.refseq_start, spliceSite.refseq_end);
						spliceSite.refseq = Fasta.rc(spliceSite.refseq);
						if (r.variant.ref.length() > 1 || r.variant.alt.length() > 1)// ins or del overlap splice site
						{
							spliceSite.altseq = null;// assume that splice site is always disrupted in this case. We should search
											// for nearby cryptic splice site in alternative sequence later.
						} else {
							// single nucleotide variant
							spliceSite.altseq = Arrays.copyOfRange(chrSeq, spliceSite.refseq_start, spliceSite.refseq_end);
							spliceSite.altseq[r.variant.pos - spliceSite.refseq_start] = (byte) r.variant.alt.charAt(0);
							spliceSite.altseq = Fasta.rc(spliceSite.altseq);
						}

						if (distanceToIntronEnd > 0)
							spliceSite.index = "EX" + (introns.size() - intronIdx) + "-" + distanceToIntronEnd;
						else
							spliceSite.index = "IVS" + (introns.size() - intronIdx) + "+" + (1 - distanceToIntronEnd);
					}

				}

			}
		}

		// what if type == null ??? if this is not a splice variant according to
		// autopvs1 criteria, but splice variant according to VEP. See clinvar:928280
		// for example.

		if (spliceSite.type.equals("donor")) {
			formatDonor(spliceSite.refseq);
			formatDonor(spliceSite.altseq);
		} else if (spliceSite.type.equals("acceptor")) {
			formatAcceptor(spliceSite.refseq);
			formatAcceptor(spliceSite.altseq);
		}

		return spliceSite;
	}
	

	public static void formatAcceptor(byte[] seq) {
		if(seq == null)
			return;
		for (int i = 0; i < seq.length; i++) {
			byte c = seq[i];
			if (i >= ACCEPTOR_INTRON - 2 && i < ACCEPTOR_INTRON)
				c = (byte) Character.toUpperCase((char) c);
			else
				c = (byte) Character.toLowerCase((char) c);
			seq[i] = c;
		}
	}

	public static void formatDonor(byte[] seq) {
		if(seq == null)
			return;
		for (int i = 0; i < seq.length; i++) {
			byte c = seq[i];
			if (i >= DONOR_EXON && i < DONOR_EXON + 2)
				c = (byte) Character.toUpperCase((char) c);
			else
				c = (byte) Character.toLowerCase((char) c);
			seq[i] = c;
		}
	}

}
