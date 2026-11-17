package ru.biosoft.mutationeffect.mc;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

public class SpliceSiteCombiner {

	
	static class SpliceSite
	{
		int index;// index in the list of splice sites
		int pos;//zero based chr coordinate (RC(chr) coordinate if transcript on reverse strand) of nucleotide just before exon-intron junction (or intron-exon junction) 
		SpliceSiteType type;
		List<SpliceSiteMapping> mappings;//from ref to alt for refSpliceSites, and from alt to ref for altSpliceSites
	}
	
	static class SpliceSiteMapping
	{
		SpliceSite a;
		SpliceSite b;
		boolean changed;
	}
	
	List<SpliceSite> refSpliceSites = new ArrayList<>();
	List<SpliceSite> altSpliceSites = new ArrayList<>();
	
	static class SplicedTranscript
	{
		public SplicedTranscript() {
			spliceSiteIndices = new ArrayList<>();
		}
		public SplicedTranscript(SplicedTranscript t) {
			spliceSiteIndices = new ArrayList<>(t.spliceSiteIndices);
		}

		List<Integer> spliceSiteIndices;//indices in the list of splice sites
	}

	List<SplicedTranscript> buildIntronRetentionAndExonSkippingVariants(SplicedTranscript refTranscript) {
		boolean[] remove = new boolean[refTranscript.spliceSiteIndices.size()];
		List<Integer> optionalSpliceSites = new ArrayList<>();
		for(int i = 0; i < refTranscript.spliceSiteIndices.size(); i++)
		{
			int index = refTranscript.spliceSiteIndices.get(i);
			SpliceSite ss = refSpliceSites.get(index);
			if(ss.mappings.isEmpty())
				remove[i] = true;
			else
			{
				boolean allChanged = true;
				for(SpliceSiteMapping m : ss.mappings)
					if(!m.changed)
					{
						allChanged = false;
						break;
					}
				if(allChanged)
					optionalSpliceSites.add(i);
			}
		}
		
		int setSize = optionalSpliceSites.size();
		if(setSize > 16)
			throw new RuntimeException("Too many changed splice sites");
		if(setSize == 0)
			return removeSpliceSites(refTranscript, remove);
		List<SplicedTranscript> result = new ArrayList<>();
		for(int b = 0; b < 1 << (setSize - 1); b++)
		{
			int cur = b;
			for(int i = 0; i < setSize; i++, cur >>= 1)
			{
				boolean value = (cur & 1) == 1;
				remove[optionalSpliceSites.get(i)] = value;
			}
			
			result.addAll(removeSpliceSites(refTranscript, remove));
		}
		return result;
	}
	public static void main(String[] args) {
		System.out.println("1<<0=" + (1<<0));
		System.out.println("1<<1=" + (1<<1));
		System.out.println("1<<1=" + (1<<-1));
		System.out.println("1<<<-1=" + (1 << 1));
		System.out.println("2>>1=" + (2>>1));
	}
	
	List<SplicedTranscript> removeSpliceSites(SplicedTranscript refTranscript, boolean[] remove)
	{
		List<SpliceSite> spliceSites = new ArrayList<>();
		for(int i = 0; i < refTranscript.spliceSiteIndices.size(); i++)
			if(!remove[i])
			{
				int index = refTranscript.spliceSiteIndices.get(i);
				SpliceSite ss = refSpliceSites.get(index);
				spliceSites.add(ss);
			}
		
		return buildSplicedTranscripts(spliceSites);
	}
	
	List<SplicedTranscript> buildSimilarTranscripts()
	{
		List<SplicedTranscript> extendedReferenceTranscripts = new ArrayList<>();
		for(SplicedTranscript t : refSplicedTranscripts)
		{
			List<SplicedTranscript> extension = buildIntronRetentionAndExonSkippingVariants(t);
			extendedReferenceTranscripts.addAll(extension);
		}
		extendedReferenceTranscripts = removeDuplicates(extendedReferenceTranscripts);
		List<SplicedTranscript> result = new ArrayList<>();
		for(SplicedTranscript t : extendedReferenceTranscripts)
			result.addAll( buildSimilarTranscripts(t) );
		return result;
	}
	
	//Here we don't want to build all possible alternatively spliced transcripts but rather follow transcript set  in reference database
	List<SplicedTranscript> buildSimilarTranscripts(SplicedTranscript refTranscript)
	{
		List<SplicedTranscript> result = new ArrayList<>();
		for(int i = 0; i < refTranscript.spliceSiteIndices.size(); i+=2)
		{
			SpliceSite refDonor = refSpliceSites.get(i);
			SpliceSite refAcceptor = refSpliceSites.get(i+1);
			
			boolean added = false;
			for(SpliceSiteMapping donorMapping : refDonor.mappings)
				for(SpliceSiteMapping acceptorMapping : refAcceptor.mappings)
				{
					SpliceSite altDonor = donorMapping.b;
					SpliceSite altAcceptor = acceptorMapping.b;
					added |= addIntron(result, altDonor, altAcceptor);
				}
			
			if(!added)
			{
				//????
				return Collections.emptyList();
				//donor or acceptor disrupted on alt chr
				
				//build exon skipping variants
				//if donor is disrupted use donor of previous intron
				//if acceptor is disrupted use acceptor of next intron
			}
				
			
		}
		return result;
	}
	
	private boolean addIntron(List<SplicedTranscript> result, SpliceSite donor, SpliceSite acceptor) {
		if(donor.pos >= acceptor.pos)
			return false;
		boolean added = false;
		for(SplicedTranscript t : result)
		{
			if(!t.spliceSiteIndices.isEmpty())
			{
				int lastIdx = t.spliceSiteIndices.get(t.spliceSiteIndices.size()-1);
				SpliceSite prevAcceptor = altSpliceSites.get(lastIdx);
				if(prevAcceptor.pos >= donor.pos)
					continue;
			}
				
			t.spliceSiteIndices.add(donor.index);
			t.spliceSiteIndices.add(acceptor.index);
			added = true;
		}
		return added;
	}

	List<SplicedTranscript> refSplicedTranscripts = new ArrayList<>();
	
	List<SplicedTranscript> buildSplicedTranscripts(List<SpliceSite> spliceSites)
	{
		List<SplicedTranscript> result = new ArrayList<>();
		result.add(new SplicedTranscript());
		int i = 0;
		while(i < spliceSites.size())
		{
			//seek to the next donor
			while(spliceSites.get(i).type != SpliceSiteType.DONOR )
			{
				i++;
				if(i >= spliceSites.size())
					return result;
			}
			
			//find downstream acceptor
			int j = i+1;
			while(spliceSites.get(j).type != SpliceSiteType.ACCEPTOR)
			{
				j++;
				if(j >= spliceSites.size())
					return result;
			}
			
			List<SplicedTranscript> newResult = new ArrayList<>();
			do {
				for(SplicedTranscript t : result)
				{
					SplicedTranscript newT = new SplicedTranscript(t);
					newT.spliceSiteIndices.add(spliceSites.get(i).index);
					newT.spliceSiteIndices.add(spliceSites.get(j).index);
					newResult.add(newT);
				}
				j++;
			}
			//all acceptors up to the next donor site
			while(j < spliceSites.size() && spliceSites.get(j).type == SpliceSiteType.ACCEPTOR);
				
			result = newResult;
		}
		return result;
	}
}
