package ru.biosoft.mutationeffect.mc.mgene;

import java.util.ArrayList;
import java.util.List;

import org.omg.CORBA.INTERNAL;

import ru.biosoft.mutationeffect.data.Interval;

public class TranscriptModel {
	
	//Transcription can start at some base in the tss interval
	public Interval tss;

	//Transcript can stop at some base in the tes interval
	public Interval tes;
	
	public List<IntronModel> introns = new ArrayList<>();//sorted from 5' to 3'
	
	public void cleanInvalid()
	{
		List<IntronModel> validIntrons = new ArrayList<>();
		int minAcceptor = -1;
		
		Interval maxTranscriptBounds = new Interval(tss.from, tes.to);
		
		//Here I assume that splicing of introns occurs in the order from the 5' to the 3'
		for(IntronModel intron : introns)
		{
			intron.cleanInvalid(maxTranscriptBounds);
			
			int minDonor = Integer.MAX_VALUE;
			for(Interval donor : intron.donorJunctions)
				if(donor.from>minAcceptor && donor.from < minDonor)
					minDonor = donor.from;
			if(minDonor == Integer.MAX_VALUE)
			{
				//no valid donor site for this intron,
				//Either skip splicing of this intron (intron retention)
				//or use acceptor sites of this intron in previous intron (exon skipping)
				
				continue;
			}
			
			minAcceptor = Integer.MAX_VALUE;
			for(Interval acceptor : intron.acceptorJunctions)
				if(acceptor.from > minDonor && acceptor.from < minAcceptor)
					minAcceptor = acceptor.from;

			if(minAcceptor == Integer.MAX_VALUE)
				continue;//no valid acceptor site for this intron, skip splicing of this intron (intron retention in processed transcript)
			
			validIntrons.add(intron);
		}
		introns = validIntrons;
	}

	public boolean isValid() {
		if(tss == null || tss.getLength() < 1)
			return false;
		if(tes == null || tes.getLength() < 1)
			return false;
		if(tss.from >= tes.to)
			return false;
		return true;
	}
}
