package ru.biosoft.mutationeffect.mc;

import java.util.ArrayList;
import java.util.List;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.data.ChrAlias;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.Genome;
import ru.biosoft.mutationeffect.data.Interval;
import ru.biosoft.mutationeffect.data.coord_mapping.CoordinateMapping;
import ru.biosoft.mutationeffect.data.coord_mapping.MappingByVariant;
import ru.biosoft.mutationeffect.data.coord_mapping.ReverseStrandMapping;
import ru.biosoft.mutationeffect.data.gene.Gene;
import ru.biosoft.mutationeffect.data.gene.Genes;
import ru.biosoft.mutationeffect.data.gene.Transcript;
import ru.biosoft.mutationeffect.data.sequence.AltSequence;
import ru.biosoft.mutationeffect.data.sequence.RCSequence;
import ru.biosoft.mutationeffect.data.sequence.Sequence;
import ru.biosoft.mutationeffect.data.sequence.SequenceArray;
import ru.biosoft.mutationeffect.mc.mgene.GeneModel;
import ru.biosoft.mutationeffect.mc.mgene.IntronModel;
import ru.biosoft.mutationeffect.mc.mgene.TranscriptModel;


//Given a reference gene model and genomic variant, calculate alternative gene model(s)
//Gene model includes exon/intron structure and reading frame, namely:
// * transcription start site
// * transcription end site
// * acceptor splice sites
// * donor splice sites
// * translation start site
// * translation end site

public class MolecularCalculator extends VariantAttributeCalculator {
	
	private Genes genes;
	private ChrAlias chroms;
	private Genome genome;
	DonorSpliceSiteMutation donorMutation = new DonorSpliceSiteMutation();
	AcceptorSpliceSiteMutation acceptorMutation = new AcceptorSpliceSiteMutation();
	
	public static final String ATTR_NAME = "AltGeneModel";

	@Override
	public void init(AppContext context) throws Exception {
		genes = Data.getData(Genes.class, context);
		chroms = Data.getData(ChrAlias.class, context);
		genome = Data.getData(Genome.class, context);
		donorMutation.init(context);
		acceptorMutation.init(context);
	}
	
	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}

	@Override
	public void calculate(Variant v, Result r) throws Exception {
		Interval varInterval;
		if(v.isInsertion())
			varInterval = new Interval(v.pos, v.pos+1);
		else
			varInterval = new Interval(v.pos, v.pos+v.ref.length()-1);
		
		for(Gene gene : genes.geneIndex.queryOverlapping(v.chr, varInterval.from, varInterval.to))
		{
			GeneModel altGeneModel = buildAltGeneModel(gene, v);
			r.variantAttributes.add(new VariantAttribute<GeneModel>(ATTR_NAME, altGeneModel));
		}
		
	}

	private GeneModel buildAltGeneModel(Gene gene, Variant v) {
		Sequence chrSeq = new SequenceArray(v.chr, genome.chromosomes.get(v.chr));
		CoordinateMapping ref2alt = new MappingByVariant(v, chrSeq.length());
		Sequence altChrSeq = new AltSequence(chrSeq, v);
		
		Sequence chrSeqRC = new RCSequence(chrSeq);
		Sequence altChrSeqRC = new RCSequence(altChrSeq);
		CoordinateMapping ref2altRC = new ReverseStrandMapping(ref2alt);
		
		Sequence myChrSeq, myAltChrSeq;
		CoordinateMapping myRef2Alt;
		if(gene.isOnPositiveStrand())
		{
			myChrSeq = chrSeq;
			myAltChrSeq = altChrSeq;
			myRef2Alt = ref2alt;
		}else
		{
			myChrSeq = chrSeqRC;
			myAltChrSeq = altChrSeqRC;
			myRef2Alt = ref2altRC;
		}
		
		GeneModel geneModel = new GeneModel();
		//we are interested in all transcripts of a gene, even if they are not affected by variation
		for (Transcript t : gene.transcripts) {
			Interval tLocation = t.getLocation();
			if(!t.isOnPositiveStrand())
				tLocation = convertToRC(tLocation, chrSeq.length());
			Interval altPreMRNA = buildAltPreMRNA(myRef2Alt, tLocation);
			if (altPreMRNA == null) {
				// No transcript
			} else {
				List<Interval> exons = t.getExonLocations();
				if(!t.isOnPositiveStrand())
					exons = convertToRC(exons, chrSeq.length());
				TranscriptModel tModel = buildSplicingOnAlt(ref2alt, exons, altPreMRNA, myChrSeq, myAltChrSeq);
				if(tModel.isValid())
					geneModel.transcripts.add(tModel);
			}
		}

		return geneModel;
	}

	

	private List<Interval> convertToRC(List<Interval> locs, int chrLength) {
		List<Interval> res = new ArrayList<>();
		for(Interval loc : locs)
			res.add(convertToRC(loc, chrLength));
		return res;
	}
	private Interval convertToRC(Interval location, int chrLength) {
		return new Interval(converToRC(location.to, chrLength), converToRC(location.from, chrLength));
	}
	private int converToRC(int pos, int chrLength) {
		return chrLength-1-pos;//pos is zero based
	}

	private Interval buildAltPreMRNA(CoordinateMapping ref2alt, Interval refPreMRNACoords)
	{
		//We try to map known gene bounds on reference to alt. sequence.
		//If tss can not be mapped directly (was deleted) assume that transcription will start from the first mapped (not deleted) nucleotide of a gene
		//Here reference transcript always on positive strand
		//TODO: use ref2alt.getR and .getL
		int tssOnRef = refPreMRNACoords.from;
		int tssOnAlt = ref2alt.get(tssOnRef);
		if(tssOnAlt == -1)
			for(int x = refPreMRNACoords.from; x <= refPreMRNACoords.to; x++)
			{
				tssOnAlt = ref2alt.get(x);
				if(tssOnAlt != -1)
					break;
			}
		int tesOnRef = refPreMRNACoords.to;
		int tesOnAlt = ref2alt.get(tesOnRef);
		if(tesOnAlt == -1)
			for(int x = refPreMRNACoords.to; x >= refPreMRNACoords.from; x--)
			{
				tesOnAlt = ref2alt.get(x);
				if(tesOnAlt != -1)
					break;
			}
		if(tssOnAlt == -1 || tesOnAlt == -1)
			return null;
		return new Interval(tssOnAlt, tesOnAlt);
	}
	
	private TranscriptModel buildSplicingOnAlt(CoordinateMapping ref2alt, List<Interval> refExonLocations, Interval altPreMRNA, Sequence chrSeq, Sequence altChrSeq)
	{
		TranscriptModel tModel = new TranscriptModel();
		tModel.tss = new Interval(altPreMRNA.from, altPreMRNA.from);
		tModel.tes = new Interval(altPreMRNA.to, altPreMRNA.to);
		for(int i = 0; i < refExonLocations.size()-1; i++)
		{
			IntronModel intron = new IntronModel();
			tModel.introns.add(intron);
			
			int donorFrom = refExonLocations.get(i).to;
			Interval donorJunction = new Interval(donorFrom, donorFrom+1);
			analyzeSpliceSiteMutation(donorMutation, donorJunction, chrSeq, altChrSeq, ref2alt, intron.donorJunctions);
			
			
			int acceptorTo = refExonLocations.get(i+1).from;
			Interval acceptorJunction = new Interval(acceptorTo-1, acceptorTo);
			analyzeSpliceSiteMutation(acceptorMutation, acceptorJunction, chrSeq, altChrSeq, ref2alt, intron.acceptorJunctions);
			
		}
		tModel.cleanInvalid();
		return tModel;
	}
	
	
	public void analyzeSpliceSiteMutation(SpliceSiteMutation siteMutation, Interval spliceJunction,
			Sequence chrSeq, Sequence altChrSeq, CoordinateMapping ref2alt,
			List<Interval> result)
	{
		Site junctionRef = new Site(chrSeq, spliceJunction);
		Site siteRef = siteMutation.createSiteFromJunction(junctionRef);
		//TODO: do not consider site if it is not changed by mutation
		siteMutation.consider(siteRef, ref2alt, altChrSeq);
		if(!siteMutation.preservedSites.isEmpty())
		{
			for (DisruptedSpliceSite dss : siteMutation.preservedSites)
				result
					.add(siteMutation.junctionFromMotifLocation(dss.altSite.location));
		}else
		{
			for (CrypticSpliceSite css : siteMutation.crypticSites)
				result
					.add(siteMutation.junctionFromMotifLocation(css.motifLocation));
		}
	}
}
